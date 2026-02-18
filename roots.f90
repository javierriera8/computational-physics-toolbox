module roots 
implicit none

!Este módulo cotiene las subrutinas desarrolladas para encontrar ceros (roots) de funciones.
!Son subrutinas propias de la práctica 3.
!En todas ellas se utiliza una función fun que viene definida por una subrutina que devuelve
!el valor de la propia función y de su derivada, a modo de ejemplo:

! subroutine fun(x, fu, dfu)
!     implicit none
!     double precision :: d, g, derg, k2

!     g = 

!     derg = -m*grav + k1 * d + k2 * d**(1.50d0)
    
! end subroutine g_subrutina


contains

    !NewtonRap(x0, eps, fun, niter, xarrel) subrutina que encuentra un
    !cero de una función "fun" dada, alrededor del punto x0, con la
    !precisión eps. mediante el método de Newton-Ralphson. Requiere de
    !la función y su derivada

    subroutine NewtonRap(x0, eps, fun, niter, xarrel, k2)
        implicit none
        double precision x0, eps, xarrel, k2
        double precision error, fu, dfu, x
        integer niter
        external fun

        niter = 0 !ponemos el iterador a 0
        x = x0 !empezamos con el valor dado

        do

            call fun(x, fu, dfu, k2) !calculamos la funcion y su derivada
            xarrel = x - (fu/dfu) !calculamos la aproximación del cero
            error = abs(xarrel - x) !calculamos error
            niter = niter + 1 !actualizamos iterador

            if (error < eps) then !si el error es menor que la precisión, tenemos la solución
                exit
            else
                x = xarrel !en caso contrario, reasignamos x y repetimos proceso
            endif

        enddo

    end subroutine NewtonRap





    !Bisection(A,B,eps,fun,niter,xarrel) subrutina que encuentra un cero
    !de una función "fun" dada mediante el método de la bisección, en
    !el intervalo [A,B] con la precisión eps. Requiere que la función cambie
    !de signo en [a,b]

    subroutine Bisection(a,b,eps,fun, niter, xarrel)
        implicit none
        double precision :: eps, xarrel
        double precision :: error
        double precision :: fc, c, fa, a, fb, b, dummy
        integer :: niter, nitermax

        niter=0

        nitermax = (log((b-a)/eps)/log(2.0)) - 1!calculamos las iteraciones necesarias para la precisión requerida

        do niter=0,nitermax + 1 !numero maximo de iteraciones

            call fun(b, fb, dummy) !calculamos la funcion en b
            call fun(a, fa, dummy) !calculamos la funicon en a

            if(abs(fb) < eps) then !descartamos caso de raíz en los márgenes
                write(*,*) "La raíz está en los márgenes."
                xarrel = b
                exit
            else if (abs(fa) < eps) then
                write(*,*) "La raíz está en los márgenes."
                xarrel = a 
                exit
            endif


            if(fb * fa > 0.0) then !comprobamos que los márgenes son adecuados
                write(*,*) "Introduce otros márgenes a y b"
                exit
            endif

            c = (a + b)/2 !calculamos el punto c
            call fun(c, fc, dummy) !calculamos la funcion en c
            error = abs(a - b) !el error

            if (error < eps ) then
                xarrel = c
                exit !si en el punto c se anula, lo tenemos
            endif

            if (fc * fa < 0.0d0) then
                b = c

            else
                a = c

            endif

        enddo

    end subroutine Bisection


end module roots