module montecarlo
implicit none
contains


    !subrutina montecarlo_1d(fun, a, b, n, resul, error) calcula la integral entre
    !a y b de la función fun, con n sumandos, imprimiendo el resultado en la variable
    !resul y el error teórico en la variable error
    subroutine montecarlo_1d(fun, a, b, n, resul, error)
        implicit none
        double precision :: fun, a, b, resul, error, t, suma, suma_2, X
        integer i, n

        suma = 0.0d0
        suma_2 = 0.0d0

        do i=1,n 
            t = rand()
            x = (b-a)*t + a
            suma = suma + fun(x)
            suma_2 = suma_2 + fun(x)**2
        enddo 

        resul = ((b-a)/n) * suma
        error = ((b-a)/sqrt(dble(n))) * sqrt((suma_2/n) - (suma/n)**2) 


    end subroutine montecarlo_1d



    !subrutina montecarlo_sampleo(fun, dist, nums(n), a, b, n, resul, error) 
    !calcula la integral de la funcion fun entre a y b, que se puede
    ! samplear con la distribución dist, mediante n números nums. Imprime
    ! el resulado en resul y con error

    subroutine montecarlo_sampleo(fun, dist, nums, n,nmax, resul, error)
        implicit none
        double precision :: fun, dist, resul, error, suma, suma_2, nums(nmax)
        integer :: i, n, nmax

        suma = 0.0d0
        suma_2 = 0.0d0

        do i=1,n
            suma = suma + (fun(nums(i)))/(dist(nums(i)))
            suma_2 = suma_2 + ((fun(nums(i)))/(dist(nums(i))))**2
        enddo

        resul = suma/n
        error = (1/(sqrt(dble(n)))) * sqrt((suma_2/n) - (suma/n)**2)
        
    end subroutine montecarlo_sampleo



    !subroutine montecarlo_multidim(fun, dist, nums, m, n, nmax, resul, error)
    !calcula la integral de la función multidimensional fun de m dimensiones
    !lo hace mediante n iteraciones y con los números aleatorios nums que siguen
    !la distribución dist. Imprime el resultado en resul y el correspondiente 
    !error. El parámetro nmax es para el tamaño de la matriz nums(m,nmax)

    subroutine montecarlo_multidim(fun, dist, nums, m, n, nmax, resul, error)
        implicit none
        double precision :: fun, dist, nums(m, nmax), resul, error, suma, suma_2
        integer m, n, i, nmax

        suma = 0.0d0
        suma_2 = 0.0d0

        do i=1,n
            suma = suma + (fun(nums(:,i))/dist(nums(:,i)))
            suma_2 = suma_2 + (fun(nums(:,i))/dist(nums(:,i)))**2
        enddo

        resul = suma/n
        error = (1/(sqrt(dble(n)))) * sqrt((suma_2/n) - (suma/n)**2)

    end subroutine montecarlo_multidim


    
end module montecarlo