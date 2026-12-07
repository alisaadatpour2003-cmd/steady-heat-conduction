# Steady Heat Conduction in a Plate

MATLAB coursework for the steady two-dimensional Laplace equation with four boundary temperatures. A five-point finite difference stencil on a 61 by 41 grid is advanced in place with Gauss–Seidel sweeps. The script compares the result with a continuous analytical solution and plots the temperature field, convergence and absolute error.

Run heat_plate_ex2.m in MATLAB. The class report records MATLAB R2025b. An independent double-precision reproduction reached the update tolerance after 6,626 sweeps and found a maximum absolute error of approximately 6.31e-5 at (1.50 m, 1.25 m). The stopping tolerance measures change per sweep; the absolute error includes spatial discretization.
