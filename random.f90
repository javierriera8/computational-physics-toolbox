module random
use constants
implicit none
contains

! Este módulo contiene todas las subrutinas relacionadas con la práctica 4, 
! sobre los números aleatorios. Las distribuciones y demás funciones vienen
!definidas como una funcion, por ejemplo:

    

    ! !function gauss(x) es la distribución gaussiana normalizada, con mu y sigma arbitrarias,
    ! !que deberán ser definidas en parameters, la activaremos definiendo previamente mu y sigma en parameters

    ! double precision function gauss(x)
    !     implicit none
    !     double precision :: x

    ! gauss = (1/sqrt(2*pi)) * ( ( exp( -0.5d0 * ((x-mu)/sigma)**2 ) ) / sigma  )

    ! end function gauss



    ! !funcion cauchy(x) es la distribución de cauchy/Lorentz, con una gamma
    ! !y x_0 que vendran definidos en parameters. 
    !En caso necesario, la activamos, definiendo previamente gamma y x_0 en parameters

    ! double precision function cauchy(x)
    !     implicit none
    !     double precision :: x

    !     cauchy = gamma/(pi*((x-x_0)**2 + gamma**2))

    ! end function cauchy




    !subrutina histograma(ndat,xdata,ncaixes,xhisto,histo,errhisto) que
    !generi un histograma normalitzat de ncaixes fent servir les ndat dades de xdata(ndat).
    !La sortida és: xhisto(ncaixes) (el valor central de la caixa), histo(ncaixes) (la barra
    !corresponent) i l’error de cada barra a errhisto(ncaixes).

    subroutine histograma(ndat, xdata, ncaixes, xhisto, histo, errhisto)
        implicit none
        double precision ::  xdata(ndat), xhisto(ncaixes), histo(ncaixes), errhisto(ncaixes)
        integer :: ndat, ncaixes

        double precision :: xmax, xmin, caixes_mida, caixa_min, caixa_max
        integer :: i, j

        !1. buscamos el maximo y el mínimo
        xmax = xdata(1)
        xmin = xdata(1)

        do j = 2,ndat
            if(xdata(j) > xmax) then
                xmax = xdata(j)
            else if(xdata(j) < xmin) then
                xmin = xdata(j)
            endif
        enddo
        
        !2.0 Inicializamos el vector histo(ncaixes) con 0 en todas las posiciones

        do i=1,ncaixes
            histo(i) = 0.0d0
        enddo

        !2. número de valores en las cajas, y cálculo del valor central
        caixes_mida = (xmax - xmin)/ ncaixes

        !3. contar los valores en cada caja
        do i=0,(ncaixes-1)
            caixa_min = xmin + i * caixes_mida
            caixa_max = caixa_min + caixes_mida

            xhisto(i+1) = caixa_min + (caixes_mida/2)

            do j=1,ndat
                if(xdata(j) .ge. caixa_min .and. xdata(j) .le. caixa_max) then
                    histo(i+1) = histo(i+1) + 1.0d0
                endif
            enddo


        enddo

        !4. calculamos el error y despues, normalizamos la distribución
        do i=1,ncaixes
            errhisto(i) = (1/(caixes_mida * sqrt(dble(ndat)))) * sqrt((histo(i)/ndat) * (1.0d0 - (histo(i)/ndat))) 
            histo(i) = histo(i)/(ndat * caixes_mida)
        enddo

    end subroutine histograma




    !subrutina gauss_boxmuller(ndat,xgaus) que generi ndat nombres gaussians de
    !valor mitjà zero i variància igual a 1 mitjançant el mètode de box-müller

    subroutine gauss_boxmuller(ndat,xgaus)
        implicit none
        double precision :: xgaus(ndat)
        integer :: ndat

        double precision :: r(ndat), phi(ndat), xi1, xi2
        integer :: i

        call srand(seed)

        do i=1,ndat
            xi1 = rand()
            xi2 = rand()

            phi(i) = 2 * pi * xi2
            r(i) = sqrt(-2.0d0 * log(xi1))

            xgaus(i) = r(i) * cos(phi(i))

        enddo

    end subroutine gauss_boxmuller




    ! !subrutina cauchy_cambioar(ndat, xcauchy) que proporciona ndat números
    ! !distribuidos según la distribución de cauchy (más arriba como función)
    ! !con gamma y x_0 definidas en el apartado constants. Como su distribucion
    !la activamos solo si hace falta

    ! subroutine cauchy_cambiovar(ndat,xcauchy)
    !     implicit none
    !     double precision :: xcauchy(ndat)
    !     integer :: ndat, j

    !     call srand(seed)

    !     do j=1,ndat
    !         x = rand()
    !         xcauchy(j) = x_0 + gamma*tan(pi*(x - 0.5d0))
    !     enddo
    
    ! end subroutine





    !subrutina acceptacio_rebuig(ndat,xnums,fun,a,b,M) que generi nombres aleatoris, mitjançant el mètode 
    !de acceptació-rebuig. Els nombres es guarden a xnums(ndat) distribuïts segons la 
    !distribució fun(x), definida entre a i b i amb una cota superior M. (fun com a external). 

    subroutine acceptacio_rebuig(ndat,xnums,fun,a,b,M)
        implicit none
        double precision :: xnums(ndat), fun, a, b, M
        integer ndat
        double precision :: x, p, x1, x2
        integer i

        call srand(seed)

        do i=1,ndat

            do 
                x1 = rand()
                x2 = rand()
                x = (b-a)*x1 + a
                p = M * x2

                if(fun(x) .ge. p) then
                    xnums(i) = x
                    exit
                endif
            enddo

        enddo

    end subroutine acceptacio_rebuig


    
end module random