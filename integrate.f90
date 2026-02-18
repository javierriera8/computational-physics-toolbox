module integrate
implicit none
contains

! Este módulo contiene las subrutinas desarrolladas en la práctica 4,
! las cuales sirven para realizar integrales definidas. En ambos casos, realizan
! la integral de la función "funcio" (definida como una function) entre x1 y x2 
! con 2^k intervalos. La función viene definida, por ejemplo, como:

! double precision function YCrommelin(x)
!     implicit none
!     double precision :: x

!     YCrommelin = a * sqrt(1 - ((x + 2*b)/b)**2) 
    
! end function YCrommelin


    !subroutine metodetrapezis(x1, x2, k, funcio,resul) utiliza la regla de los 
    !trapecios con 2^k intervalos, para calcular la integral entre x1 y x2 de
    !funcion y ponerlo en resul
    subroutine metodetrapezis(x1,x2,k,funcio,resul)
        implicit none
        integer :: k, i, N
        double precision :: x1,x2,resul, h, x(2**k + 1), f(2**k + 1), funcio

        N = 2**k

        h = (x2 - x1)/(N)

        do i=0,N !generamos los números correspondientes para el paso dado
            x(i+1) = x1 + i*h
        enddo


        do i=1,N+1 !generamos los f(x) correspondientes 
            f(i) = funcio(x(i))
        enddo

        resul = h * (f(1)/2) !ponderación del primer valor

        do i=2,N
            resul = resul + h*f(i) !ponderación de los valores intermedios
        enddo

        resul = resul + h * (f(N+1)/2) !ponderación del último valor
        
    end subroutine metodetrapezis


    !subroutine metodesimpson(x1, x2, k, funcio,resul) utiliza la regla de 
    !simpson con 2^k intervalos, para calcular la integral entre x1 y x2 de
    !funcion y ponerlo en resul
    subroutine metodesimpson(x1, x2, k, funcio , resul)
        implicit none
        integer :: k, i, N
        double precision :: x1,x2,resul, h, x(2**k + 1), f(2**k + 1), funcio
        100 FORMAT(3E14.8) !definición del formato

        N = 2**k

        h = (x2 - x1)/(N)

        do i=0,N !generamos los números correspondientes para el paso dado
            x(i+1) = x1 + i*h
        enddo

        do i=1,N+1 !generamos los f(x) correspondientes 
            f(i) = funcio(x(i))
        enddo

        resul = (h/3) * f(1) !ponderación del primer valor

        do i=2,N, 2 !llenamos con la aportación de los índices pares
            resul = resul + (h/3)* 4 * f(i)
        enddo

        do i=3,N, 2 !llenamos con la aportación de los índices impares
            resul = resul + (h/3)* 2 * f(i)
        enddo

        resul = resul + (h/3) * f(N+1) !llenamos con la aportación del úlitmo índice
        
    end subroutine metodesimpson



    
end module integrate