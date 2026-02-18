module edos
implicit none
contains

! !El módulo edos contiene las subrutinas desarrolladas en la práctica 7, correspondientes
! !al método de euler y euler punto medio (mejorado) para resolver ecuaciones diferenciales.
! !en ambos casos, el input viene dado por una subrutina func, que se debe definir
! !como external y depende de la ecuación a resolver. Por ejemplo, para el problema del 
! !péndulo simple, f'' + (g/l)sin(f) = 0:

! subroutine oscilador(t, y, f)
!      implicit none
!      double precision :: t, y(2), f(2)

!      f(1) = y(2)

!      f(2) = (-g/l) * sin(y(1))

!  end subroutine oscilador



    !subrutina euler(func, y, h, n, y0, x0, m, x) para aplicar el método de Euler simple
    !func es la función que aparece en el método, que viene dada como subrutina
    !con parámetros func(x,y, f) que devuelve su propio valor. y(m,n) son las m soluciones
    !buscadas en los n puntos x(n). y0(m) son las m condiciones iniciales en x0. m es el
    !número de funciones solucion (y por ende, el grado de la ecuación original)

    subroutine euler(func, y, h, n, y0, x0, m, x)
    implicit none
        double precision :: y(m,n), x(n), y0(m), x0, h, f(m)
        integer :: n, m, i 

        !primero generamos los n valores con un espaciado de h:
        do i=1,n
            x(i) = x0 + (i-1)*h
        enddo

        !ahora asignamos el punto incial de la solución:
        y(:,1) = y0

        !ahora calculamos el resto de puntos por euler:
        do i=1,(n-1)
            call func(x(i), y(:,i), f(:))
            y(:,i+1) = y(:,i) + h * f(:)
        enddo

    end subroutine euler


    !subrutina euler_punto_medio(func, y, h, n, y0, x0, m, x), idéntica a la
    !subrutina euler pero aplicando el método de euler mejorado, que 
    !calcula la derivada con el punto posterior y anterior

    subroutine euler_punto_medio(func, y, h, n, y0, x0, m, x)
    implicit none
        double precision :: y(m,n), x(n), y0(m), x0, h, f(m)
        integer :: n, m, i 

        !primero generamos los n valores con un espaciado de h:
        do i=1,n
            x(i) = x0 + (i-1)*h
        enddo

        !ahora asignamos el punto incial de la solución:
        y(:,1) = y0

        !ahora calculamos el segundo punto por euler normal
        call func(x(1), y(:,1), f(:))
        y(:,2) = y(:,1) + h * f(:)

        !y el resto de puntos con la regla del punto medio
        do i=2,(n-1)
            call func(x(i), y(:,i), f(:))
            y(:,i+1) = y(:,i-1) + 2*h*f(:)
        enddo

    end subroutine euler_punto_medio





    !SUBRUTINA MIRUNGEKUTTA4
    !hace un solo paso de rungekutta4
    !ecuacion es una subrutina con la parte derecha de la ecuacion a resolver
    !x_in e y_in(vector) son los puntos a partir de los cuales hace el paso
    !y_out es el vector de runge kutta ya aplicado
    !neqs es la dimensión de y_in, y_out
    !h es el paso

    subroutine miRungeKutta4(ecuacion, x_in, y_in, y_out, neqs, h)
        implicit none
        integer :: neqs
        double precision :: x_in, y_in(neqs), y_out(neqs), h
        double precision :: k1(neqs), k2(neqs), k3(neqs), k4(neqs) 
        double precision :: x_aux, y_aux(neqs)

        call ecuacion(x_in, y_in, k1) !calculamos el k1

        x_aux = x_in + 0.50d0*h
        y_aux = y_in + 0.50d0*h*k1
        call ecuacion(x_aux, y_aux, k2) !calculamos el k2

        x_aux = x_in + 0.50d0*h
        y_aux = y_in + 0.50d0*h*k2
        call ecuacion(x_aux, y_aux, k3) !calculamos el k3

        x_aux = x_in + h
        y_aux = y_in + h*k3
        call ecuacion(x_aux, y_aux, k4) !calculamos el k4

        y_out = y_in + (h/6.0d0)*(k1 + 2.0d0*k2 + 2.0d0*k3 + k4) !calculamos el punto final

    end subroutine miRungeKutta4



!Al utilizar esta subrutina, debemos iterar con un bucle, con estructura similar al siguiente:

! x_in = [-20.0d0, 10.0d0] !definimos las condiciones iniciales
! do j=0,N !donde N es el número de pasos a realizar
!     t = j*h
!     call miRungeKutta4(coulomb, t, x_in, x_out, neqs, h) !calculamos un paso de RK4
!     x_in = x_out
! enddo
!
!Dentro del bucle definimos las comprobaciones necesarias (nos guardamos un número, imprimimos o lo que sea)




! !También nos pueden pedir utilizar el método del artillero (especialmente con RK4) este consiste en
! buscar el valor de un determinado parámetro Q (que lo habremos declarado en nuestro modulo constants
! que verifica unas ciertas condiciones de contorno, además
! de las condiciones iniciales. Es decir, nos dan un x_f(t_f) y queremos encontrar dicho Q. Para ello
! aplicamos el método de la secante:


!     1.Integramos la ec diferencial con RK4 y el Q1 que nos dan.

!         Q = Q1 !iteramos primero con Q1
!         x_in = [-20.0d0, 10.0d0] !definimos las condiciones iniciales

!         do j=0,N
!             t = j*h
!             call miRungeKutta4(coulomb, t, x_in, x_out, neqs, h) !calculamos un paso de RK4
!             x_in = x_out
!         enddo

!     2. Buscamos la distancia del punto final encontrado a la condicion de contorno impuesta

!         d1 = x_out(1) - x_f

!     3. Repetimos 1 y 2 pero para Q2

!         Q = Q2 !iteramos luego con Q2
!         x_in = [-20.0d0, 10.0d0] !definimos las condiciones iniciales

!         do j=0,N
!             t = j*h
!             call miRungeKutta4(coulomb, t, x_in, x_out, neqs, h) !calculamos un paso de RK4
!             x_in = x_out
!         enddo

!         d2 = x_out(1) - x_f

!     4. A partir de aquí iterarmos hasta encontrar la solución, ponemos un 
!     máximo por seguridad del código. Calcularemos una tercera Q (Q3)

!         do l=1,1000 !número máximo de iteraciones


!             !calculamos el nuevo Q3
!             Q3 = (Q1*d2 - Q2*d1)/(d2 - d1)

!     5. Repetimos el proceso de los puntos 1 y 2 con esta nueva Q3

!             Q_h = Q3 !iteramos luego con Q2
!             x_in = [-20.0d0, 10.0d0] !definimos las condiciones iniciales

!             do j=0,N
!                 t = j*h
!                 call miRungeKutta4(coulomb, t, x_in, x_out, neqs, h) !calculamos un paso de RK4
!                 x_in = x_out
!             enddo

!             d3 = x_out(1) - x_f

!     6. Aplicamos el criterio de convergencia, si la nueva distancia es menor que la precisión
!     requerida, paramos, si no, reasignamos variables y repetimos

!             if(abs(d3) < eps) then
!                 return
!             else
!                 Q1 = Q2
!                 Q2 = Q3
!                 d1 = d2 
!                 d2 = d3
!             endif

!         enddo

 
end module edos