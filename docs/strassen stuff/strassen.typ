#let basic = [
Matrix multiplication can be done by a "Divide and Conquer" method, involving these steps in repeat:
 - Split the matrix into 4 blocks right at the center
 - Perform basic matrix multiplication as if it was a 2x2 matrix multiplication, which involves 8 total multiplications.
 - For each multiplication, repeat the process until it becomes an actual 2x2 matrix multiplication, then work back up.

The main computational complexity comes from multiplication, and since this is just a re-order of plain matrix multiplication, there is no improvement in performance for doing this way. Volker Strassen found out that by reordering the formulaes, the number of multiplications can be reduced to 7, at a cost of more matrix addition/subtraction, which is much less computationally intensive.
]

#let openmp = [
Since this is a recursive function, simply putting `#pragma omp parallel` onto the function will not do. This is where tasking comes in.

The function `strassen()` is first enclosed in a `#pragma omp parallel`, following immediately with `#pragma omp single` so that only 1 thread runs the function itself.

`strassen()` calls itself on the 7 multiplications, and we will turn each of those calls into a task, using `#pragma omp task`. `if(N > CUTOFF)` cuts the taskmaking process to ensure a reasonable number of tasks are created, reducing task creation overhead. `firstprivate` passes the current data of the variables into the task. The last `strassen` call is not tasked because the thread itself will run it. The threads will pick up those tasks and run them, and `taskwait` serves as a checkpoint for the root thread to continue with the function.
]

#let openmpi = [
MPI has a downside to OpenMP is that MPI does not have dedicated tasking like OpenMP, and since each node has its own memory and runs its own program, workaounds must be implemented.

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
