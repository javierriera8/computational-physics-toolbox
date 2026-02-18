# Fortran Computational Physics Toolbox

![Fortran](https://img.shields.io/badge/Fortran-90-purple)
![License](https://img.shields.io/badge/License-MIT-green)
![Status](https://img.shields.io/badge/Status-Educational-yellow)

A comprehensive, modular collection of numerical algorithms implemented in **Fortran 90** for solving physical problems. Developed as a core toolkit for Computational Physics studies.

## Features

The library is structured into independent modules, making it easy to include specific functionalities in your projects:

### 1. Numerical Analysis (`roots`, `derivate`, `integrate`)
* **Root Finding:**
    * Newton-Raphson method (with derivative input).
    * Bisection method.
* **Differentiation:**
    * Numerical derivative calculation using 3-point formulas.
* **Integration:**
    * Trapezoidal Rule.
    * Simpson's Rule.

### 2. Stochastic Methods (`random`, `montecarlo`)
* **Random Number Generation:**
    * Gaussian distribution generator (Box-Müller transform).
    * Rejection Method (Acceptance-Rejection).
    * Normalized Histogram generation with error estimation.
* **Monte Carlo Integration:**
    * 1D Monte Carlo integration.
    * Importance Sampling.
    * Multidimensional Monte Carlo integration.

### 3. Differential Equations (`edos`, `edps`)
* **Ordinary Differential Equations (ODEs):**
    * Euler Method.
    * Improved Euler Method (Midpoint).
    * Runge-Kutta 4th Order (RK4).
    * Shooting Method (for boundary value problems).
* **Partial Differential Equations (PDEs):**
    * Poisson Equation solver.
    * Iterative solvers: Jacobi, Gauss-Seidel, and Successive Over-Relaxation (SOR).

## Usage

### Prerequisites
You need a Fortran compiler, such as `gfortran`.

### Compilation
The modules are interdependent. It is recommended to compile them in the following order:

```bash
# Example manual compilation
gfortran -c constants.f90
gfortran -c roots.f90
gfortran -c derivate.f90
gfortran -c integrate.f90
gfortran -c random.f90
gfortran -c montecarlo.f90
gfortran -c edos.f90
gfortran -c edps.f90
gfortran -c main.f90
gfortran *.o -o physics_toolbox