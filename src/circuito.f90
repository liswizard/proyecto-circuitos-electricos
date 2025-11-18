

```fortran
! ======================================================
! Programa Principal: Análisis de Circuitos Eléctricos
! Métodos: Eliminación Gaussiana y Jacobi
! Autor: [Tu Nombre]
! Repositorio: https://github.com/liswizard/proyecto-circuitos-electricos
! ======================================================

program circuito
  implicit none
  integer, parameter :: n = 6
  integer :: i, j, k, iter, maxit
  real*8 :: A(n,n), b(n), x(n), xnew(n), tol, sum_val
  real*8 :: R1, R2, R3, R4, R5, R6, V1, V2

  ! ---------------------------------------------------------
  ! Datos del circuito
  ! ---------------------------------------------------------
  R1 = 5.d0
  R2 = 5.d0
  R3 = 10.d0
  R4 = 4.d0
  R5 = 15.d0
  R6 = 4.d0

  V1 = 20.d0
  V2 = 10.d0

  print *, "============================================="
  print *, "   ANALISIS DE CIRCUITOS ELECTRICOS"
  print *, "   Métodos Numéricos: Gauss vs Jacobi"
  print *, "   Repositorio: github.com/liswizard/proyecto-circuitos-electricos"
  print *, "============================================="
  print *, ""

  ! ---------------------------------------------------------
  ! Construcción del sistema A x = b
  ! ---------------------------------------------------------
  A = 0.d0
  b = 0.d0

  ! Ecuación 1: KCL nodo superior izquierdo (I1 = I2 + I3)
  A(1,1) = 1.d0
  A(1,2) = -1.d0
  A(1,3) = -1.d0
  b(1)   = 0.d0

  ! Ecuación 2: KCL nodo superior derecho (I3 = I4 + I5)
  A(2,3) = 1.d0
  A(2,4) = -1.d0
  A(2,5) = -1.d0
  b(2)   = 0.d0

  ! Ecuación 3: KCL nodo inferior (I2 + I5 = I6)
  A(3,2) = 1.d0
  A(3,5) = 1.d0
  A(3,6) = -1.d0
  b(3)   = 0.d0

  ! Ecuación 4: KVL malla izquierda (V1 - I1*R1 - I2*R2 = 0)
  A(4,1) = R1
  A(4,2) = R2
  A(4,3) = 0.d0
  b(4)   = V1

  ! Ecuación 5: KVL malla derecha (V2 - I4*R4 - I5*R5 = 0)
  A(5,4) = R4
  A(5,5) = R5
  b(5)   = V2

  ! Ecuación 6: KVL malla exterior (V1 - I1*R1 - I3*R3 - I4*R4 - V2 = 0)
  A(6,1) = R1
  A(6,3) = R3
  A(6,4) = R4
  b(6)   = V1 - V2

  ! ---------------------------------------------------------
  ! Verificar la matriz antes de resolver
  ! ---------------------------------------------------------
  print *, "MATRIZ DEL SISTEMA A:"
  print *, "---------------------"
  do i = 1, n
     print '(6F10.4)', (A(i,j), j=1,n)
  end do
  
  print *, ""
  print *, "VECTOR b:"
  print *, "---------"
  print '(6F10.4)', b
  print *, ""

  ! ---------------------------------------------------------
  ! ELIMINACION GAUSSIANA
  ! ---------------------------------------------------------
  call gauss(n, A, b, x)

  print *, "============================================="
  print *, "   SOLUCIÓN POR ELIMINACIÓN GAUSSIANA"
  print *, "============================================="
  do i = 1, n
     print '(A,I1,A,F12.6,A)', ' I', i, ' = ', x(i), ' A'
  end do
  print *, ""

  ! ---------------------------------------------------------
  ! MÉTODO DE JACOBI
  ! ---------------------------------------------------------
  tol   = 1.0d-8
  maxit = 5000
  xnew = 0.1d0  ! Inicialización mejorada

  call jacobi(n, A, b, xnew, tol, maxit, iter)

  print *, "============================================="
  print *, "   SOLUCIÓN POR MÉTODO DE JACOBI"
  print *, "============================================="
  do i = 1, n
     print '(A,I1,A,F12.6,A)', ' I', i, ' = ', xnew(i), ' A'
  end do
  print *, ""
  print '(A,I3)', ' Iteraciones requeridas: ', iter
  print *, ""

  ! ---------------------------------------------------------
  ! Verificación de la solución
  ! ---------------------------------------------------------
  print *, "============================================="
  print *, "   VERIFICACIÓN (A*x - b)"
  print *, "============================================="
  do i = 1, n
     sum_val = 0.d0
     do j = 1, n
        sum_val = sum_val + A(i,j) * x(j)
     end do
     print '(A,I1,A,ES12.4)', ' Residuo(', i, ') = ', sum_val - b(i)
  end do

  print *, ""
  print *, "============================================="
  print *, "   ANÁLISIS COMPLETADO EXITOSAMENTE"
  print *, "============================================="

end program circuito
