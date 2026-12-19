# Sequence alignment
This is an assignment we got in Parallel Computing course, the goal was to create a Sequence alignment code that allows one mutation, using MPI, OpenMP and CUDA.

The text file format should be as shown in the example files.

Compile the code using:
``` bash
cd parallel_project
make build
```

To run the code after compilation, from the `parallel_project` directory, type:
``` bash
mpiexec -n <number of threads> ./program < <file name>
```
