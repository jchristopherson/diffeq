module benchmark_clock
    use iso_fortran_env, only : int64, real64
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    use omp_lib, only : omp_get_wtime, omp_get_wtick
    implicit none
    private
    public :: benchmark_time
contains
    function benchmark_time() result(seconds)
        real(real64) :: seconds, tick
        integer(int64) :: count, rate

        call system_clock(count, rate)
        tick = omp_get_wtick()
        if (rate > 0) then
            if (.not.ieee_is_finite(tick) .or. tick <= 0.0d0 .or. &
                1.0d0 / real(rate,real64) <= tick) then
                seconds = real(count,real64) / real(rate,real64)
                return
            end if
        end if
        if (.not.ieee_is_finite(tick) .or. tick <= 0.0d0) error stop "Wall clock is unavailable"
        seconds = omp_get_wtime()
    end function
end module
