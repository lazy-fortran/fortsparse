! The README shows example/first_solve.f90 verbatim. Fails when the two differ.
program test_readme_example
    implicit none
    character(len=:), allocatable :: readme, example

    call read_text("README.md", readme)
    call read_text("example/first_solve.f90", example)
    if (index(readme, "```fortran" // new_line("a") // example // "```") == 0) then
        print '(a)', "README.md does not contain example/first_solve.f90 verbatim"
        error stop 1
    end if
    print '(a)', "README example matches example/first_solve.f90"

contains

    subroutine read_text(path, text)
        character(len=*), intent(in) :: path
        character(len=:), allocatable, intent(out) :: text
        integer :: unit, size_bytes
        open (newunit=unit, file=path, access="stream", form="unformatted", &
            status="old", action="read")
        inquire (unit=unit, size=size_bytes)
        allocate (character(len=size_bytes) :: text)
        read (unit) text
        close (unit)
    end subroutine read_text

end program test_readme_example
