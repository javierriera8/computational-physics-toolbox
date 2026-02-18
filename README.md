# Fortran Computational Physics Toolbox

![Fortran](https://img.shields.io/badge/Fortran-90-purple)
![License](https://img.shields.io/badge/License-MIT-green)

Una colección modular de algoritmos numéricos implementados en **Fortran 90** para resolver problemas físicos. Esta librería fue desarrollada como parte de la asignatura de Física Computacional y abarca desde la búsqueda de raíces hasta la resolución de ecuaciones en derivadas parciales (EDPs).

## Contenido del Repositorio

El código está estructurado en módulos independientes (`modules`) que pueden ser importados según se necesite:

### 1. Análisis Numérico Básico
* **Raíces (`roots`):**
    * Método de Bisección.
    * Método de Newton-Raphson.
* **Derivación (`derivate`):**
    * Cálculo de derivada numérica (fórmulas de 3 puntos).
* **Integración (`integrate`):**
    * Regla del Trapecio.
    * Regla de Simpson.

### 2. Métodos Estocásticos y Monte Carlo
* **Aleatoriedad (`random`):**
    * Generación de histogramas normalizados.
    * Distribución Gaussiana (Método Box-Müller).
    * Método de Aceptación-Rechazo.
* **Monte Carlo (`montecarlo`):**
    * Integración Monte Carlo 1D.
    * Muestreo por importancia (Importance Sampling).
    * Integración Multidimensional.

### 3. Ecuaciones Diferenciales
* **Ordinarias (EDOs - `edos`):**
    * Método de Euler y Euler Mejorado (Punto Medio).
    * Runge-Kutta de 4º orden (RK4).
    * Método del Disparo (Shooting Method) para problemas de contorno.
* **Parciales (EDPs - `edps`):**
    * Solucionador de la Ecuación de Poisson.
    * Métodos iterativos: Jacobi, Gauss-Seidel y Sobrerrelajación Sucesiva (SOR).

## Uso y Compilación

### Prerrequisitos
Necesitas un compilador de Fortran, como `gfortran`.

### Compilación Manual
Debido a las dependencias entre módulos, el orden de compilación es importante:

```bash
gfortran -c src/constants.f90
gfortran -c src/roots.f90
gfortran -c src/derivate.f90
gfortran -c src/integrate.f90
gfortran -c src/random.f90
gfortran -c src/montecarlo.f90
gfortran -c src/edos.f90
gfortran -c src/edps.f90
gfortran -c src/main.f90
gfortran *.o -o mi_programa.exe