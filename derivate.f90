module derivate
implicit none

contains

    ! Este módulo contiene todas las subrutinas escritas en la práctica 3
    ! relacionadas con el cálculo de la derivada numérica de una función.
    ! La subrutina derfun(ndat, x, fu, dfu) calcula la derivada numérica
    ! para un conjunto de puntos (x,f(x)) dados por dos vectores con ndat datos
    ! y lo devuelve en el vector dfu(ndat)

    subroutine derfun(ndat, x, fu, dfu)
        implicit none
        integer :: ndat, i
        double precision :: x(ndat), fu(ndat), dfu(ndat)

        dfu(1) = (fu(2) - fu(1))/(x(2)-x(1)) !derivada en el extremo inferior

        dfu(ndat) = (fu(ndat) - fu(ndat - 1))/(x(ndat) - x(ndat-1)) !derivada en el extremo superior

        do i= 2, (ndat-1)

            dfu(i) = (fu(i+1) - fu(i-1))/(x(i+1) - x(i-1))

        enddo

    end subroutine derfun

    
end module derivate