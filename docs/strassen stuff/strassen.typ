#let basic = [
  Matrix multiplication can be done by a "Divide and Conquer" method, involving these steps in repeat:
  - Split the matrix into 4 blocks right at the center
  - Perform basic matrix multiplication as if it was a 2x2 matrix multiplication, which involves 8 total multiplications.
  - For each multiplication, repeat the process until it becomes an actual 2x2 matrix multiplication, then work back up.

  The main computational complexity comes from multiplication, and since this is just a re-order of plain matrix multiplication, there is no improvement in performance for doing this way. Volker Strassen found out that by reordering the formulaes, the number of multiplications can be reduced to 7, at a cost of more matrix addition/subtraction, which is much less computationally intensive. The 7 multiplications are as follows:
  #let nl = $
    \
    & #v(-1em) \
  $
  $
    &#h(4pt) M_"1" = (A_"11" + A_"22") * (B_"11" + B_"22") #nl
    &#h(4pt) M_"2" = (A_"21" + A_"22") * B_"11" #nl
    &#h(4pt) M_"3" = A_"11" * (B_"12" - B_"22") #nl
    &#h(4pt) M_"4" = A_"22" * (B_"21" - B_"11") #nl
    &#h(4pt) M_"5" = (A_"11" + A_"12") * B_"22" #nl
    &#h(4pt) M_"6" = (A_"21" - A_"11") * (B_"11" + B_"12") #nl
    &#h(4pt) M_"7" = (A_"12" - A_"22") * (B_"21" + B_"22") #nl
  $

  Once the 7 multiplications are done, the final matrix is reassembled following the formulaes
  #let nl = $
    \
    & #v(-1em) \
  $
  $
    &#h(4pt) C_"11" = M_"1" + M_"4" - M_"5" + M_"7" #nl
    &#h(4pt) C_"12" = M_"3" + M_"5" #nl
    &#h(4pt) C_"21" = M_"2" + M_"4" #nl
    &#h(4pt) C_"22" = M_"1" - M_"2" + M_"3" + M_"6" #nl
  $

  Similar to the Core algorithm, the function signature for $f_#($circle.filled.small$)$ is also

  #let nl = $
    \
    & #v(-1em) \
  $
  $
    &"int" "matmul"(#nl
      &#h(4pt) "float" ast ast "matA", #h(4pt) "int" h_"matA", #h(4pt) "int" w_"matA", #nl
      &#h(4pt) "float" ast ast "matB", #h(4pt) "int" h_"matB", #h(4pt) "int" w_"matB", #nl
      &#h(4pt) "float" ast ast "matOutbuf" #nl
      &);
  $

  However, the function `matmul()` only serves as a wrapper, as well as pre- and post-processing the matrices for Strassen algorithm, its function signature being

  #let nl = $
    \
    & #v(-1em) \
  $
  $
    & "void" "strassen"(#nl & #h(4pt) "float" ast ast "matA", #h(4pt) "float" ast ast "matB", #nl & #h(4pt) "float" ast ast "matC", #h(4pt) "int" N #nl
                                                                                                    )
  $

  Note that N is the size for all 3 square matrices matA, matB and matC.

  The algorithm proceeds as follows. First, we find the smallest number that is a power of 2, such that it is larger than the width and height of both matrices. We name this number N. The matrices are then enlarged and zero-padded to become square matrices with the size of N. Then both enlarged matrices and N are passed into `strassen()`, along with a result matrix
  #let nl = $
    \
    & #v(-1em) \
  $
  $
    & #h(4pt) "strassen"("A", "B", "C", "N")
  $

  Inside `strassen()`, it recursively breaks the input matrices into 4 blocks, preemptively adds or subtracts the submatrices as needed, and calls `strassen()` for each of the 7 multiplications. The recursion ends when the matrices are reduced to 1, at which point it returns the result number (in a 1x1 matrix C)

  #let nl = $
    \
    & #v(-1em) \
  $
  $
    &#h(4pt) "if" (N == 1) \{ #nl
    &#h(4pt) #h(16pt) c[0] = a[0] * b[0]; #nl
    &#h(4pt) #h(16pt) "return"; #nl
    &#h(4pt) \} #nl
  $

  The four partitions of the result matrix are then re-assembled according to the equations above.

  `matmul()` then truncates zero-pads out of the matrix to obtain the resulting matrix.
]

#let openmp = [
  Since this is a recursive function, simply putting `#pragma omp parallel` onto the function will not do. This is where tasking comes in.

  The function `strassen()` is first enclosed in a `#pragma omp parallel`, following immediately with `#pragma omp single` so that only 1 thread runs the function itself.

  `strassen()` calls itself on the 7 multiplications, and we will turn each of those calls into a task, using `#pragma omp task`. For example, the calculation of $M_1$
  #let nl = $
    \
    & #v(-1em) \
  $
  $
    &#h(4pt) "#pragma omp task default(none) firstprivate(l1, r1, m1, h) if(N > CUTOFF)" #nl
    &#h(4pt) #h(16pt) "strassen(l1, r1, m1, h);" #nl
  $
  `if(N > CUTOFF)` cuts the taskmaking process to ensure a reasonable number of tasks are created, reducing task creation overhead. When the condition is true, no more tasks are created, instead switching to serial computation. `firstprivate` passes the current data of the variables into the task. The last `strassen` call is not tasked because the thread itself will run it. The threads will pick up those tasks and run them, and `taskwait` serves as a checkpoint for the root thread before going to the assembly phase, which requires all 7 multiplications to be finished.
]

#let openmpi = [
  MPI does not have straightforward tasking like OpenMP, instead relies on data distribution and message passing to parallelize.

  The general concept is to break the calculation down, one whole layer at a time, so 1 calculation becomes 7, 7 becomes 343. These calculations are then distributed to all other processors, including itself. Once it's done, the root node (node 0) collects and combine all of them into the final resulting matrix.

  `mat_mul()`: Sends all other ranks other than 0 to `worker()` awaiting data. Rank 0 unrolls the algorithm, packs the matrices to calculate into buffers L and R, M being the result matrices buffer, then ship them off to other processors using `MPI_Send()`. Once the workers finish all calculations, they are combined back into the resultimg matrix using `combine()`.

  `expand()`: Very similar to Strassen algorithm itself, except it's job is to pack the matrices to do the Strassen algorithm instead of actually doing it (+ initial addition/subtraction). Only the root node calls this.

  `worker()`: Wrapper function in charge of receiving operands from `mat_mul()` using `MPI_Recv()`, and sends result back to root node once it's done. Nodes that are not the root node will call this.

  `combine()`: Called by the root node to assemble the resulting matrices from other workers into the final matrix. It works back from the bottom up, forming square matrices from smaller matrices from the layer above it.

  `strassen()` is kept the same and is where the main calculation is done. It is sequential, and as such is viable to be parallelized by OpenMP.
]

#let hybrid = [
  The program is kept exactly the same as MPI, but `strassen()` now has parallel tasking just like OpenMP. `expand()` also has tasking but generally is not worth because the depth usually hovers around 1-2, translating to 1-343 processors total.
]

#basic

#[---]
#v(1em)

#openmp

#[---]
#v(1em)

#openmpi

#[---]
#v(1em)

#hybrid
