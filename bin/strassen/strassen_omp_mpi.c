#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpi.h>
#include <omp.h>

#include <limits.h>
#include <stdint.h>
#include <assert.h>

#define SEPARATORS ", \t\r\n\v\f"
#define CUTOFF 32

#define TAG_OPERANDS 0
#define TAG_RESULT 1

const char FILE_PATH_A[] = "matmul_a.csv";
const char FILE_PATH_B[] = "matmul_b.csv";
const char RES_PATH[] = "matmul_strassen_omp_mpi.csv";

/*
 * Reads a CSV file into a newly allocated flat, row-major float array.
 *
 * On success: returns a malloc'd float* of (*numRows * *numCols) elements
 *             (caller must free it). Element (r, c) is m[r * *numCols + c].
 * On failure: returns NULL, and *numRows and *numCols are set to 0.
 *
 * Rows are delimited by '\n'. Blank lines are ignored. Every row must
 * contain the same number of values.
 */
float *read_csv(const char *file_path, int *numRows, int *numCols)
{
    if (!numRows || !numCols)
        return NULL;

    *numRows = 0;
    *numCols = 0;

    FILE *in = fopen(file_path, "rb");
    if (!in)
        return NULL;

    if (fseek(in, 0, SEEK_END) != 0)
    {
        fclose(in);
        return NULL;
    }
    long size = ftell(in);
    if (size < 0 || fseek(in, 0, SEEK_SET) != 0)
    {
        fclose(in);
        return NULL;
    }

    char *buf = malloc((size_t)size + 1);
    if (!buf)
    {
        fclose(in);
        return NULL;
    }

    size_t got = fread(buf, 1, (size_t)size, in);
    int read_failed = ferror(in);
    fclose(in);
    if (read_failed)
    {
        free(buf);
        return NULL;
    }
    buf[got] = '\0';

    float *data = NULL;
    size_t count = 0, cap = 0;
    size_t rows = 0, cols = 0, cur = 0; // cur = values seen in the current row
    const char *p = buf;
    int ok = 1;

    for (;;)
    {
        // Skip separators, watching for row ends. The *p check is required
        // because strchr() treats the terminating '\0' as part of the string.
        while (*p && (*p == '\n' || strchr(SEPARATORS, *p)))
        {
            if (*p == '\n' && cur > 0) // end of a non-blank row
            {
                if (rows == 0)
                    cols = cur;
                else if (cur != cols) // ragged row
                {
                    ok = 0;
                    goto done;
                }
                rows++;
                cur = 0;
            }
            p++;
        }

        if (*p == '\0') // end of data
            break;

        char *end;
        float value = strtof(p, &end);
        if (end == p) // not a number
        {
            ok = 0;
            goto done;
        }

        if (count == cap) // grow storage
        {
            size_t new_cap = cap ? cap * 2 : 256;
            if (new_cap < cap || new_cap > SIZE_MAX / sizeof(float))
            {
                ok = 0;
                goto done;
            }
            float *tmp = realloc(data, new_cap * sizeof(float));
            if (!tmp)
            {
                ok = 0;
                goto done;
            }
            data = tmp;
            cap = new_cap;
        }

        data[count++] = value;
        cur++;
        p = end;
    }

    // Last row without a trailing newline
    if (cur > 0)
    {
        if (rows == 0)
            cols = cur;
        else if (cur != cols)
        {
            ok = 0;
            goto done;
        }
        rows++;
    }

    if (rows == 0 || rows > INT_MAX || cols > INT_MAX) // empty file or too large
        ok = 0;

done:
    free(buf);

    if (!ok)
    {
        free(data);
        return NULL;
    }

    *numRows = (int)rows;
    *numCols = (int)cols;
    return data;
}
int write_csv(const float *matrix, int numRows, int numCols)
{
    FILE *fp = fopen(RES_PATH, "w");
    if (fp == NULL)
    {
        perror("Failed to open file");
        return -1;
    }

    for (int i = 0; i < numRows; i++)
    {
        for (int j = 0; j < numCols; j++)
        {
            fprintf(fp, "%f", matrix[i * numCols + j]);
            if (j < numCols - 1)
            {
                fputc(',', fp);
            }
        }
        fputc('\n', fp);
    }

    fclose(fp);
    return 0;
}

int min_pow_2(const int x)
{
    int ret = 1;
    while (x > ret)
    {
        ret *= 2;
    }

    return ret;
}

int pow_7(int d)
{
    int r = 1;
    while (d-- > 0)
        r *= 7;
    return r;
}

void die(char *msg)
{
    fprintf(stderr, "%s\n", msg);
    MPI_Abort(MPI_COMM_WORLD, 1);
}

int unroll_depth(int size, int N)
{
    int depth = 0, leaves = 1;
    while (leaves < size && (N >> (depth + 1)) >= 1)
    {
        leaves *= 7;
        depth++;
    }
    return depth;
}

/**
 * Non-destructive. Must free both returned matrix and `in` once its done.
 */
float *enlarge_matrix(float *in, int inRows, int inCols, int outRows, int outCols)
{
    if (!in || inRows <= 0 || inCols <= 0 || outRows < inRows || outCols < inCols)
        return NULL;

    float *out = calloc((size_t)outRows * outCols, sizeof(float));
    if (!out)
        return NULL;

    // #pragma omp parallel for default(none) shared(inRows, inCols, outRows, outCols, in, out)
    for (int r = 0; r < inRows; r++)
    {
        memcpy(&out[r * outCols], &in[r * inCols], (size_t)inCols * sizeof(float));
    }

    return out;
}

void add_into(float *a, float *b, float *c, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        c[i] = a[i] + b[i];
    }
}

void sub_into(float *a, float *b, float *c, size_t n)
{
    for (size_t i = 0; i < n; i++)
    {
        c[i] = a[i] - b[i];
    }
}

/**
 * Assumes a dimensions are even
 */
void divide_matrix_to_4(float *a, float *a1, float *a2, float *a3, float *a4, int aR, int aC)
{
    assert(aR % 2 == 0 && aC % 2 == 0);

    int hR = aR / 2;
    int hC = aC / 2;

    for (int r = 0; r < hR; r++)
    {
        memcpy(&a1[r * hC], &a[r * aC], hC * sizeof(float));
        memcpy(&a2[r * hC], &a[r * aC + hC], hC * sizeof(float));
        memcpy(&a3[r * hC], &a[(r + hR) * aC], hC * sizeof(float));
        memcpy(&a4[r * hC], &a[(r + hR) * aC + hC], hC * sizeof(float));
    }
}

void strassen(float *a, float *b, float *c, int N)
{
    if (N == 1)
    {
        c[0] = a[0] * b[0];
        return;
    }

    int h = N / 2;
    size_t q = (size_t)h * h;

    // 8 matrices from subdivisions, 7 m's, 10 temporary buffers for strassen
    float *buffer = malloc(25 * q * sizeof(float));

    if (!buffer)
    {
        fprintf(stderr, "Strassen: out of memory\n");
        abort();
    }

    float *a11 = buffer, *a12 = a11 + q, *a21 = a12 + q, *a22 = a21 + q;
    float *b11 = a22 + q, *b12 = b11 + q, *b21 = b12 + q, *b22 = b21 + q;
    float *m1 = b22 + q, *m2 = m1 + q, *m3 = m2 + q, *m4 = m3 + q, *m5 = m4 + q, *m6 = m5 + q, *m7 = m6 + q;
    float *l1 = m7 + q, *r1 = l1 + q;
    float *l2 = r1 + q;
    float *r3 = l2 + q;
    float *r4 = r3 + q;
    float *l5 = r4 + q;
    float *l6 = l5 + q, *r6 = l6 + q;
    float *l7 = r6 + q, *r7 = l7 + q;

    divide_matrix_to_4(a, a11, a12, a21, a22, N, N);
    divide_matrix_to_4(b, b11, b12, b21, b22, N, N);

    add_into(a11, a22, l1, q);
    add_into(b11, b22, r1, q);
#pragma omp task default(none) firstprivate(l1, r1, m1, h) if (N > CUTOFF)
    strassen(l1, r1, m1, h);

    add_into(a21, a22, l2, q);
#pragma omp task default(none) firstprivate(l2, b11, m2, h) if (N > CUTOFF)
    strassen(l2, b11, m2, h);

    sub_into(b12, b22, r3, q);
#pragma omp task default(none) firstprivate(a11, r3, m3, h) if (N > CUTOFF)
    strassen(a11, r3, m3, h);

    sub_into(b21, b11, r4, q);
#pragma omp task default(none) firstprivate(a22, r4, m4, h) if (N > CUTOFF)
    strassen(a22, r4, m4, h);

    add_into(a11, a12, l5, q);
#pragma omp task default(none) firstprivate(l5, b22, m5, h) if (N > CUTOFF)
    strassen(l5, b22, m5, h);

    sub_into(a21, a11, l6, q);
    add_into(b11, b12, r6, q);
#pragma omp task default(none) firstprivate(l6, r6, m6, h) if (N > CUTOFF)
    strassen(l6, r6, m6, h);

    sub_into(a12, a22, l7, q);
    add_into(b21, b22, r7, q);
    strassen(l7, r7, m7, h);

#pragma omp taskwait

    // Assembly
    for (int r = 0; r < h; r++)
    {
        for (int k = 0; k < h; k++)
        {
            size_t i = (size_t)r * h + k;
            c[(size_t)r * N + k] = m1[i] + m4[i] - m5[i] + m7[i];
            c[(size_t)r * N + k + h] = m3[i] + m5[i];
            c[(size_t)(r + h) * N + k] = m2[i] + m4[i];
            c[(size_t)(r + h) * N + k + h] = m1[i] - m2[i] + m3[i] + m6[i];
        }
    }

    free(buffer);
}

void expand(float *a, float *b, int N, int depth, int idx, float *L, float *R)
{
    if (depth == 0)
    {
        size_t sz = (size_t)N * N;
        memcpy(L + idx * sz, a, sz * sizeof(float));
        memcpy(R + idx * sz, b, sz * sizeof(float));
        return;
    }

    int h = N / 2;
    size_t q = (size_t)h * h;

    // 8 matrices from subdivisions, 7 product slots, 10 operand buffers
    float *buffer = malloc(25 * q * sizeof(float));
    if (!buffer)
        die("Expand: out of memory");

    float *a11 = buffer, *a12 = a11 + q, *a21 = a12 + q, *a22 = a21 + q;
    float *b11 = a22 + q, *b12 = b11 + q, *b21 = b12 + q, *b22 = b21 + q;
    float *m1 = b22 + q, *m2 = m1 + q, *m3 = m2 + q, *m4 = m3 + q, *m5 = m4 + q, *m6 = m5 + q, *m7 = m6 + q;
    float *l1 = m7 + q, *r1 = l1 + q;
    float *l2 = r1 + q;
    float *r3 = l2 + q;
    float *r4 = r3 + q;
    float *l5 = r4 + q;
    float *l6 = l5 + q, *r6 = l6 + q;
    float *l7 = r6 + q, *r7 = l7 + q;

    divide_matrix_to_4(a, a11, a12, a21, a22, N, N);
    divide_matrix_to_4(b, b11, b12, b21, b22, N, N);

    int d = depth - 1, base = idx * 7;

    add_into(a11, a22, l1, q);
    add_into(b11, b22, r1, q);
#pragma omp task default(none) firstprivate(l1, r1, h, d, base, L, R) if (N > CUTOFF)
    expand(l1, r1, h, d, base + 0, L, R); // m1

    add_into(a21, a22, l2, q);
#pragma omp task default(none) firstprivate(l2, b11, h, d, base, L, R) if (N > CUTOFF)
    expand(l2, b11, h, d, base + 1, L, R); // m2

    sub_into(b12, b22, r3, q);
#pragma omp task default(none) firstprivate(a11, r3, h, d, base, L, R) if (N > CUTOFF)
    expand(a11, r3, h, d, base + 2, L, R); // m3

    sub_into(b21, b11, r4, q);
#pragma omp task default(none) firstprivate(a22, r4, h, d, base, L, R) if (N > CUTOFF)
    expand(a22, r4, h, d, base + 3, L, R); // m4

    add_into(a11, a12, l5, q);
#pragma omp task default(none) firstprivate(l5, b22, h, d, base, L, R) if (N > CUTOFF)
    expand(l5, b22, h, d, base + 4, L, R); // m5

    sub_into(a21, a11, l6, q);
    add_into(b11, b12, r6, q);
#pragma omp task default(none) firstprivate(l6, r6, h, d, base, L, R) if (N > CUTOFF)
    expand(l6, r6, h, d, base + 5, L, R); // m6

    sub_into(a12, a22, l7, q);
    add_into(b21, b22, r7, q);
    expand(l7, r7, h, d, base + 6, L, R); // m7

#pragma omp taskwait

    free(buffer);
}
void combine(const float *M, int N, int depth, int idx, float *c)
{
    if (depth == 0)
    {
        size_t sz = (size_t)N * N;
        memcpy(c, M + idx * sz, sz * sizeof(float));
        return;
    }

    int h = N / 2;
    size_t q = (size_t)h * h;

    float *buffer = malloc(7 * q * sizeof(float));
    if (!buffer)
        die("Combine: out of memory");

    float *m1 = buffer, *m2 = m1 + q, *m3 = m2 + q, *m4 = m3 + q, *m5 = m4 + q, *m6 = m5 + q, *m7 = m6 + q;
    float *m[7] = {m1, m2, m3, m4, m5, m6, m7};

    for (int k = 0; k < 7; k++)
        combine(M, h, depth - 1, idx * 7 + k, m[k]);

    // Assembly (same as in strassen)
    for (int r = 0; r < h; r++)
    {
        for (int k = 0; k < h; k++)
        {
            size_t i = (size_t)r * h + k;
            c[(size_t)r * N + k] = m1[i] + m4[i] - m5[i] + m7[i];
            c[(size_t)r * N + k + h] = m3[i] + m5[i];
            c[(size_t)(r + h) * N + k] = m2[i] + m4[i];
            c[(size_t)(r + h) * N + k + h] = m1[i] - m2[i] + m3[i] + m6[i];
        }
    }

    free(buffer);
}

void worker(int rank, int size, int leaves, int ln)
{
    if (rank >= leaves)
        return; // more ranks than leaf products: nothing to do

    size_t lq = (size_t)ln * ln;
    int mine = (leaves - rank + size - 1) / size;

    float *buffer = malloc(3 * (size_t)mine * lq * sizeof(float));
    if (!buffer)
        die("Worker: out of memory");
    float *L = buffer, *R = L + (size_t)mine * lq, *M = R + (size_t)mine * lq;

    for (int j = 0; j < mine; j++)
    {
        MPI_Recv(L + j * lq, (int)lq, MPI_FLOAT, 0, TAG_OPERANDS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
        MPI_Recv(R + j * lq, (int)lq, MPI_FLOAT, 0, TAG_OPERANDS, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }

#pragma omp parallel
#pragma omp single
    for (int j = 0; j < mine; j++)
#pragma omp task default(none) firstprivate(j, L, R, M, lq, ln)
        strassen(L + j * lq, R + j * lq, M + j * lq, ln);

    for (int j = 0; j < mine; j++)
        MPI_Send(M + j * lq, (int)lq, MPI_FLOAT, 0, TAG_RESULT, MPI_COMM_WORLD);

    free(buffer);
}

// a:m x n; b: n x p
float *mat_mul(float *a, float *b, int m, int n, int p)
{
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    int mx = m > n ? m : n;
    if (p > mx)
        mx = p;

    int N = min_pow_2(mx);

    int D = unroll_depth(size, N); // Strassen levels split across ranks
    int leaves = pow_7(D);         // 7^D independent products
    int ln = N >> D;               // size of each product
    size_t lq = (size_t)ln * ln;
    assert(lq <= INT_MAX);

    if (rank != 0)
    {
        worker(rank, size, leaves, ln);
        return NULL;
    }

    float *A = enlarge_matrix(a, m, n, N, N);
    float *B = enlarge_matrix(b, n, p, N, N);

    float *C = malloc((size_t)N * N * sizeof(float));
    float *ret = calloc((size_t)m * p, sizeof(float));
    float *ops = malloc(3 * (size_t)leaves * lq * sizeof(float));
    if (A == NULL || B == NULL || C == NULL || ret == NULL || ops == NULL)
    {
        // The other ranks are waiting for us, so abort the whole job
        die("Matrix multiplication: Out of memory");
    }

    float *L = ops, *R = L + (size_t)leaves * lq, *M = R + (size_t)leaves * lq;

// Split the top D levels into 7^D independent products
#pragma omp parallel
#pragma omp single
    expand(A, B, N, D, 0, L, R);
    free(A);
    free(B);

    // Send operands: leaf i is computed by rank i % size
    for (int i = 0; i < leaves; i++)
    {
        int dest = i % size;
        if (dest == 0)
            continue;
        MPI_Send(L + i * lq, (int)lq, MPI_FLOAT, dest, TAG_OPERANDS, MPI_COMM_WORLD);
        MPI_Send(R + i * lq, (int)lq, MPI_FLOAT, dest, TAG_OPERANDS, MPI_COMM_WORLD);
    }

#pragma omp parallel
#pragma omp single
    // Rank 0 computes its own share
    for (int i = 0; i < leaves; i += size)
#pragma omp task default(none) firstprivate(i, L, R, M, lq, ln)
        strassen(L + i * lq, R + i * lq, M + i * lq, ln);

    // Collect the products computed by the other ranks
    for (int i = 0; i < leaves; i++)
    {
        int src = i % size;
        if (src == 0)
            continue;
        MPI_Recv(M + i * lq, (int)lq, MPI_FLOAT, src, TAG_RESULT, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }

    combine(M, N, D, 0, C);

    for (int r = 0; r < m; r++)
    {
        memcpy(&ret[(size_t)r * p], &C[(size_t)r * N], (size_t)p * sizeof(float));
    }

    free(ops);
    free(C);
    return ret;
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);

    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    int aRows, aCols, bRows, bCols;
    float *a = NULL, *b = NULL;
    int dims[3] = {0, 0, 0};

    // Only rank 0 reads the input files
    if (rank == 0)
    {
        a = read_csv(FILE_PATH_A, &aRows, &aCols);
        b = read_csv(FILE_PATH_B, &bRows, &bCols);

        if (a == NULL || b == NULL)
        {
            fprintf(stderr, "Failed to read files.\n");
        }
        else if (aCols != bRows)
        {
            fprintf(stderr, "Matrix size mismatch.\n");
        }
        else
        {
            dims[0] = aRows;
            dims[1] = aCols;
            dims[2] = bCols;
        }
    }

    MPI_Bcast(dims, 3, MPI_INT, 0, MPI_COMM_WORLD);
    if (dims[0] == 0)
    {
        free(a);
        free(b);
        MPI_Finalize();
        return 0;
    }

    MPI_Barrier(MPI_COMM_WORLD);
    double start = MPI_Wtime();

    float *ret = mat_mul(a, b, dims[0], dims[1], dims[2]);

    double end = MPI_Wtime();

    if (rank == 0)
    {
        printf("Strassen algorithm - OpenMP + MPI time: %f\n", end - start);

        write_csv(ret, dims[0], dims[2]);
        free(a);
        free(b);
        free(ret);
    }

    MPI_Finalize();
    return 0;
}