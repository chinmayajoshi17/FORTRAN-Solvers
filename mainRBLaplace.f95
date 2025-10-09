module laplaceGenerateMesh
        use, intrinsic :: iso_fortran_env, only: dp => real64
        implicit none


        contains

        subroutine generateMesh(X, Y, xmin, xmax, ymin, ymax, nx, ny)

                real(kind = dp), intent(in) :: xmin, xmax, ymin, ymax
                integer, intent(in) :: nx, ny
                integer :: i, j
                real(kind = dp) :: dx, dy
                real(kind=dp), dimension(nx, ny), intent(out) :: X, Y

                dx = (xmax - xmin) / real(nx-1, dp)
                dy = (ymax - ymin) / real(ny-1, dp)

                do j = 1, ny
                    do i = 1, nx
                        X(i,j) = xmin + real(i-1, dp) * dx
                        Y(i,j) = ymin + real(j-1, dp) * dy
                    end do
                end do

        end subroutine generateMesh

        subroutine initialiseSolutionMesh(mesh, nx, ny)

                integer, intent(in) :: nx, ny
                real(kind = dp), dimension(nx, ny), intent(out) :: mesh
                integer :: i, j

                do j = 1, ny
                    do i = 1, nx
                        mesh(i,j) = 0.0_dp
                    end do
                end do

        end subroutine initialiseSolutionMesh
        
        subroutine applyBoundaryConditions(mesh, Y, nx, ny, boxXstart, boxXend, boxYstart, boxYend)

                integer, intent(in) :: nx, ny
                integer :: boxXstart, boxXend,  boxYstart, boxYend
                real(kind = dp), dimension(nx, ny), intent(inout) :: mesh
                real(kind = dp), dimension(nx, ny), intent(in) :: Y

                ! set boundary values
                mesh(1,:) = Y(1,:)/4.0_dp ! left boundary

                mesh(boxXstart:boxXend, boxYstart:boxYend) = 0.0_dp ! rectangular box

                mesh(:,1) = 0.0_dp ! bottom boundary

                mesh(:,ny) = 1.0_dp ! top boundary

                !print *, "Applied boundary conditions."
                !print *, mesh(:,:)

        end subroutine applyBoundaryConditions

        ! no initial conditions because steady state
        
end module laplaceGenerateMesh


module laplaceSolver
        use, intrinsic :: iso_fortran_env, only: dp => real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

        implicit none

        contains

subroutine solveSOR(mesh, nx, ny, maxIter, convTol, omega, boxXstart, boxXend, boxYstart, boxYend, finalIter)
    use, intrinsic :: iso_fortran_env, only: dp => real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    implicit none

    integer, intent(in) :: nx, ny, maxIter
    real(kind = dp), intent(in) :: convTol, omega
    integer :: boxXstart, boxXend,  boxYstart, boxYend
    real(kind = dp), dimension(nx, ny), intent(inout) :: mesh
    integer :: iter, i, j
    integer, intent(out) :: finalIter
    real(kind = dp) :: error, diff, SOR0, mesh0

    ! Data region encloses the entire iterative process
    !$acc data copy(mesh)
    do iter = 1, maxIter
        error = 0.0_dp

        ! STEP 1: RED PASS 🔴
        ! Update all "red" points in parallel.
        !$acc parallel loop collapse(2) reduction(+:error) private(mesh0, SOR0, diff)
        do j = 2, ny-1
            do i = 2, nx-1
                ! Update if (i+j) is even (a "red" point)
                if (mod(i + j, 2) == 0) then
                    if (i >= boxXstart .and. i <= boxXend .and. j >= boxYstart .and. j <= boxYend) then
                        cycle
                    end if
                    
                    mesh0 = mesh(i,j)
                    SOR0 = 0.25_dp * (mesh(i+1,j) + mesh(i-1,j) + mesh(i,j+1) + mesh(i,j-1))
                    mesh(i,j) = (1.0_dp - omega)*mesh0 + omega*SOR0
                    diff =  mesh(i,j) - mesh0
                    error = error + abs(diff)
                end if
            end do
        end do

        ! STEP 2: BLACK PASS ⚫
        ! Update all "black" points in parallel.
        !$acc parallel loop collapse(2) reduction(+:error) private(mesh0, SOR0, diff)
        do j = 2, ny-1
            do i = 2, nx-1
                ! Update if (i+j) is odd (a "black" point)
                if (mod(i + j, 2) == 1) then
                    if (i >= boxXstart .and. i <= boxXend .and. j >= boxYstart .and. j <= boxYend) then
                        cycle
                    end if
                    
                    mesh0 = mesh(i,j)
                    SOR0 = 0.25_dp * (mesh(i+1,j) + mesh(i-1,j) + mesh(i,j+1) + mesh(i,j-1))
                    mesh(i,j) = (1.0_dp - omega)*mesh0 + omega*SOR0
                    diff =  mesh(i,j) - mesh0
                    error = error + abs(diff)
                end if
            end do
        end do
        
        ! Update the right boundary condition
        !$acc parallel loop
        do j = boxYend + 1, ny-1
            mesh(nx,j) = mesh(nx-1,j) ! right boundary condition dPsi/dx = 0
        end do

        ! Normalize error and check for convergence
        error = error / real((nx-2)*(ny-2), dp)
        
        if (mod(iter, 100) == 0) then
            print *, "Iteration:", iter, " Error:", error
        end if
        
        if (ieee_is_nan(error)) then
            print *, "Error became NaN at iteration", iter, "! Solution is unstable."
            exit
        end if

        if (error < convTol) exit
    end do
    !$acc end data

    finalIter = iter
    if (error < convTol) then
        print *, "Solution converged after", iter, "iterations."
    else
        print *, "Stopped after reaching max iterations:", maxIter
    end if
    print *, "Final error:", error

end subroutine solveSOR


        subroutine exportResults(mesh, nx, ny, filename)
        integer, intent(in) :: nx, ny
        character(len=*), intent(in) :: filename
        real(kind = dp), dimension(nx, ny), intent(in) :: mesh
        integer :: i, j  ! <-- 'i' is already here for the loop
        integer :: unit  ! <-- Variable for the file unit
        integer :: io_status ! <-- It's better to use a descriptive name

        ! It's good practice to use a separate variable for iostat
        open(newunit=unit, file=filename, status='replace', action='write', iostat=io_status)
        
        if (io_status /= 0) then
                print *, "Error opening file:", filename
                return
        end if

        do j = 1, ny
                ! This is a slightly cleaner way to write the row with spaces
                write(unit, '(F12.6, *(A, F12.6))') mesh(1,j), (' ', mesh(i,j), i=2,nx)
        end do

        close(unit)
        print *, "Results exported to ", trim(filename)

        end subroutine exportResults
        

        
end module laplaceSolver

program main
        

        use, intrinsic :: iso_fortran_env, only: dp => real64
        use laplaceGenerateMesh
        use laplaceSolver
        implicit none

        integer, parameter :: nx = 601, ny = 401
        real(kind = dp) :: xmin = -6.0_dp, xmax = 0.0_dp, ymin = 0.0_dp, ymax = 4.0_dp
        integer, parameter :: boxXstart = 501, boxXend = 601,  boxYstart = 1, boxYend = 201


        real(kind = dp), dimension(nx, ny) :: mesh
        real(kind = dp), dimension(nx, ny) :: X, Y
        integer :: maxIter = 1000000, finalIter
        real(kind = dp) :: omega = 1.0_dp, convTol = 1.0e-6_dp

        real(kind = dp) :: simTimeStart, simTimeEnd


        call cpu_time(simTimeStart)

        call generateMesh(X, Y, xmin, xmax, ymin, ymax, nx, ny)
        call initialiseSolutionMesh(mesh, nx, ny)
        !print *, "Generated mesh grid points."
        !print *, X(:,:), Y(:,:)

        call applyBoundaryConditions(mesh, Y, nx, ny, boxXstart, boxXend, boxYstart, boxYend)
        !print *, "Initial mesh with boundary conditions:"
        !print *, mesh(:,:)

        call solveSOR(mesh, nx, ny, maxIter, convTol, omega, boxXstart, boxXend, boxYstart, boxYend, finalIter)

        !print *, "Final mesh after solving Laplace equation:"
        !print *, mesh(:,:)

        call cpu_time(simTimeEnd)

        print *, "Total simulation time (s): ", simTimeEnd - simTimeStart

        call exportResults(mesh, nx, ny, 'laplace_solution.csv')
        print *, "Results Exported"

    
end program main
