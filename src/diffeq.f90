! This file is part of diffeq.
!
! Copyright (c) 2023-2026 Jason Christopherson
!
! Permission is hereby granted, free of charge, to any person obtaining a copy
! of this software and associated documentation files (the "Software"), to deal
! in the Software without restriction, including without limitation the rights
! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is
! furnished to do so, subject to the following conditions:
!
! The above copyright notice and this permission notice shall be included in all
! copies or substantial portions of the Software.
!
! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
! SOFTWARE.
module diffeq
    use iso_fortran_env
    use diffeq_base
    use diffeq_multistep
    use diffeq_sparse_workspace, only : DIFFEQ_SPARSE_DIRECT, DIFFEQ_SPARSE_GMRES_ILUT, &
        DIFFEQ_SPARSE_GMRES_AMG, DIFFEQ_SPARSE_PARDISO, sparse_linear_solver, &
        DIFFEQ_SPARSE_SUCCESS, DIFFEQ_SPARSE_NONCONVERGENCE, DIFFEQ_SPARSE_FAILURE
    use diffeq_bdf
    use diffeq_pece
    use diffeq_rosenbrock
    use diffeq_kennedy_carpenter
    use diffeq_index_reduction
    use diffeq_containers
    use diffeq_container_io
    use diffeq_singlestep
    use diffeq_tsitouras
    use diffeq_rk45
    use diffeq_rk23
    use diffeq_rk853
end module