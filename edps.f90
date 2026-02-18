module edps
implicit none
contains
    

    !subrutina ecPoission(phi_in, phi_out, eps, icontrol) que calcula la solucion
    ! a la ecuacion de Poisson mediante el método seleccionado por la variable icontrol
    !icontrol = 1 => gauss-seidel
    !icontrol = 2 => Jacobi
    !icontrol = 3 => sobrerelaxació (w definida en el módulo constantes inicial)
    !phi_in es la matriz Nx * Ny de condiciones inciales del problema de dimension mxn
    !phi_out es la matriz de la solucion estacionaria de dimension mxn
    !rho es la fuente de la ecuacion, una funcion rho(i,j)
    !eps es la precisión deseada (la máxima entre todos los nodos)
    !h es el paso para la discretizacion


    !Deberemos definir una fuente para el problema

    ! double precision function rho(x,y)
    !     implicit none
    !     double precision x,y 

    !     rho = 1.0d0 !ºC/cm^2 uniforme

    ! end function rho



    ! También suele ser conveniente crear una subrutina que aplique las condiciones iniciales al problema.
    ! subroutine condiciones_iniciales(T, Nx, Ny)
    !     implicit none
    !     double precision :: T(0:Nx, 0:Ny)
    !     integer i,j, nx, ny

    !     do i=0,Nx
    !         T(i,0) = 20.0d0
    !         T(i,Ny) = 20.0d0
    !     enddo

    !     do j=0,Ny
    !         T(0,j) = 10.0d0
    !         T(Nx,j) = 10.0d0
    !     enddo

        
    ! end subroutine condiciones_iniciales



    !para esta subrutina es cómodo definir las variables phi_in y phi_out como
    !allocatable, especialmente en caso que se vaya a cambiar su tamaño para diferentes 
    !apartados. Se hace de la siguiente manera:

    !(preámbulo)
    !double precision, allocatable :: T_in(:,:), T_out(:,:) ! Sin tamaño fijo
    !(no hacemos nada con las variables pues no están "declaradas")
    !...
    !allocate(T_in(0:nx, 0:ny))
    !allocate(T_out(0:nx, 0:ny))
    !(hacemos lo que tengamos que hacer con ellas)
    !...
    !deallocate(T_in)
    !deallocate(T_out)
    !liberamos el espacio




    subroutine ecPoisson(phi_in, phi_out, Nx, Ny, h, w, rho, eps, icontrol, k_final)
        implicit none
        integer icontrol, i, j, Nx, Ny, k, maxiter, k_final
        double precision :: phi_in(0:Nx,0:Ny), phi_out(0:Nx,0:Ny), rho, eps, error(0:Nx,0: Ny), max_error, h, w, T_buscada(100000)

        maxiter = 10**5 !número máximo de iteraciones permitidas, por seguridad del algortimo


        phi_out = phi_in

        do k=1,maxiter

                if (icontrol == 1) then ! GAUSS-SEIDEL

                    do i=1,(Nx-1) !calculamos la nueva distribución en el interior, en los bordes ya los tenemos calculados
                        do j=1,(Ny - 1) 
                            phi_out(i,j) = (phi_in(i+1,j) + phi_out(i-1, j) + phi_in(i, j+1) + phi_out(i,j-1) + (h**2)*rho(i*h,j*h) )/4
                            error(i,j) = abs(phi_in(i,j) - phi_out(i,j)) !calculamos el error en la posicion i,j
                        enddo
                    enddo


                else if (icontrol == 2) then ! JACOBI

                    do i=1,(Nx-1) !calculamos la nueva distribución en el interior, en los bordes ya los tenemos calculados
                        do j=1,(Ny - 1) 
                            phi_out(i,j) = (phi_in(i+1,j) + phi_in(i-1, j) + phi_in(i, j+1) + phi_in(i,j-1) + (h**2)*rho(i*h,j*h) )/4
                            error(i,j) = abs(phi_in(i,j) - phi_out(i,j)) !calculamos el error en la posicion i,j
                        enddo
                    enddo


                else if (icontrol == 3) then !SOBRERLEAJACION

                    do i=1,(Nx-1) !calculamos la nueva distribución en el interior, en los bordes ya los tenemos calculados
                        do j=1,(Ny - 1) 
                            phi_out(i,j) = phi_in(i,j) + w*( phi_in(i+1,j) + phi_out(i-1, j) + phi_in(i, j+1) + phi_out(i,j-1) - 4*phi_in(i,j) + (h**2)*rho(i*h,j*h) )/4
                            error(i,j) = abs(phi_in(i,j) - phi_out(i,j)) !calculamos el error en la posicion i,j
                        enddo
                    enddo

                else 
                    write(*,*) "Icontrol incorrecto"
                endif


                !ahora ya lo tenemos calculado con el metodo correspondiente

                !ahora aplicamos el criterio de convergencia
                max_error = maxval(error) !es el máximo error registrado de entre todas las posiciones

                if (max_error < eps) then 
                    k_final = k !nos guardamos la posicion de la k final
                    RETURN !ya tenemos la solucion
                else 
                    phi_in = phi_out
                endif 

        enddo

    end subroutine ecPoisson



end module edps
