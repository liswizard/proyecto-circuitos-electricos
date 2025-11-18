! ======================================================
! Subrutinas Numéricas: Eliminación Gaussiana y Jacobi
! ======================================================

subroutine gauss(n, A, b, x)
  implicit none
  integer :: n, i, j, k
  real*8 :: A(n,n), b(n), x(n), factor, temp
  integer :: pivot

  do k = 1, n-1
     ! Pivoteo parcial para evitar división por cero
     pivot = k
     do i = k+1, n
        if (abs(A(i,k)) > abs(A(pivot,k))) pivot = i
     end do
     
     ! Intercambiar filas si es necesario
     if (pivot /= k) then
        do j = k, n
           temp = A(k,j)
           A(k,j) = A(pivot,j)
           A(pivot,j) = temp
        end do
        temp = b(k)
        b(k) = b(pivot)
        b(pivot) = temp
     endif
     
     ! Verificar que el pivote no sea cero
     if (abs(A(k,k)) < 1.0d-12) then
        print *, 'Error: Matriz singular o casi singular'
        print *, 'Pivote cero en posición:', k
        x = 0.d0
        return
     endif

     do i = k+1, n
        factor = A(i,k) / A(k,k)
        do j = k, n
           A(i,j) = A(i,j) - factor * A(k,j)
        end do
        b(i) = b(i) - factor * b(k)
     end do
  end do

  ! Sustitución hacia atrás
  x(n) = b(n) / A(n,n)
  do i = n-1, 1, -1
     x(i) = b(i)
     do j = i+1, n
        x(i) = x(i) - A(i,j) * x(j)
     end do
     x(i) = x(i) / A(i,i)
  end do

end subroutine gauss

subroutine jacobi(n, A, b, x, tol, maxit, iter)
  implicit none
  integer :: n, i, j, iter, maxit
  real*8 :: A(n,n), b(n), x(n), xold(n)
  real*8 :: sum_val, tol, error

  xold = 0.1d0  ! Inicialización mejorada

  do iter = 1, maxit
     do i = 1, n
        sum_val = 0.d0
        do j = 1, n
           if (j /= i) sum_val = sum_val + A(i,j) * xold(j)
        end do
        ! Verificar que el divisor no sea cero
        if (abs(A(i,i)) < 1.0d-12) then
           print *, 'Advertencia: Elemento diagonal pequeño en Jacobi, i=', i
           x(i) = 0.d0
        else
           x(i) = (b(i) - sum_val) / A(i,i)
        endif
     end do

     ! Error máximo
     error = 0.d0
     do i = 1, n
        if (abs(x(i) - xold(i)) > error) error = abs(x(i) - xold(i))
     end do
     
     if (error < tol) then
        return
     endif

     xold = x
  end do

  print *, 'Advertencia: Jacobi no convergió después de', maxit, 'iteraciones'
  print *, 'Error final:', error

end subroutine jacobi
