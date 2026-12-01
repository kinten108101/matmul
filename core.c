// 3: size n mismatch between matA and matB
int matmul(float *matA, int matA_h, int matA_w, float *matB, int matB_h, int matB_w, float *matOut) {
	int m = matA_h;
	if (matA_w != matB_h) {
		return 3;
	}
	int n = matA_w;
	int k = matB_w;
	for (int i = 0; i < m; i++) {
		for (int j = 0; j < k; j++) {
			float acc = 0;
			for (int oo = 0; oo < n; oo++) acc += matA[i * n + oo] * matB[oo * k + j];
			matOut[i * k + j] = acc;
		}
	}
	return 0;
}

#include <stdio.h>

int mat_print(float *matA, int matA_h, int matA_w) {
	printf("[\n");
	for (int i = 0; i < matA_h; i++) {
		for (int j = 0; j < matA_w; j++) {
			printf("%f ", matA[i * matA_w + j]);
		}
		printf("\n");
	}
	printf("]");
}

int main(int argc, char *argv[]) {
	float a[3 * 4] = {
		1, 2, 3, 4,
		1, 2, 7, 4,
		1, 2, 9, 4
	};
	float b[4 * 2] = {
		1, 2,
		1, 2,
		1, 2,
		1, 2
	};
	float c[3 * 2] = {
		-1, -1,
		-1, -1,
		-1, -1
	};
	int ret;
	ret = matmul(a, 3, 4, b, 4, 2, c);
	if (ret != 0) return ret;
	mat_print(c, 3, 2);
	return 0;
}

/*
 matrix([[10., 20.],
        [14., 28.],
        [16., 32.]])
*/
