## Basic


Matrix multiplication can be done by a "Divide and Conquer" method, involving these steps in repeat:
<ul>
<li> Split the matrix into 4 blocks right at the center
<li> Perform basic matrix multiplication as if it was a 2x2 matrix multiplication, which involves 8 total multiplications.
<li> For each multiplication, repeat the process until it becomes an actual 2x2 matrix multiplication, then work back up.
</ul>

The main computational complexity comes from multiplication, and since this is just a re-order of plain matrix multiplication, there is no improvement in performance for doing this way. Volker Strassen found out that by reordering the formulaes, the number of multiplications can be reduced to 7, at a cost of more matrix addition/subtraction, which is much less computationally intensive.


## OpenMP

Since this is a recursive function, simply putting `#pragma omp parallel` onto the function will not do. This is where tasking comes in.

The function `strassen()` is first enclosed in a `#pragma omp parallel`, following immediately with `#pragma omp single` so that only 1 thread runs the function itself.

`strassen()` calls itself on the 7 multiplications, and we will turn each of those calls into a task, using `#pragma omp task`. `if(N > CUTOFF)` cuts the taskmaking process to ensure a reasonable number of tasks are created, reducing task creation overhead. `firstprivate` passes the current data of the variables into the task. The last `strassen` call is not tasked because the thread itself will run it. The threads will pick up those tasks and run them, and `taskwait` serves as a checkpoint for the root thread to continue with the function.


## MPI