!
! ISSP Math Library - A library for solving linear systems in materials science
! Copyright (C) 2016 Mitsuaki Kawamura
! 
! This library is free software; you can redistribute it and/or
! modify it under the terms of the GNU Lesser General Public
! License as published by the Free Software Foundation; either
! version 2.1 of the License, or (at your option) any later version.
! 
! This library is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! Lesser General Public License for more details.
! 
! You should have received a copy of the GNU Lesser General Public
! License along with this library; if not, write to the Free Software
! Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
! 
! For more details, See `COPYING.LESSER' in the root directory of this library.
!
!
!> Kernel polynomial method: Chebyshev moments of a Hermitian matrix by
!! reverse communication, and the spectral function and the Green's function
!! reconstructed from them.
!!
!! With H~ = (H - b) / a, a = (emax - emin) (1 + margin) / 2 and
!! b = (emax + emin) / 2, whose eigenvalues are in [-1, 1] if those of H are
!! in [emin, emax], the moments are mu(a,n) = <l_a| T_n(H~) |r>
!! (T_n: Chebyshev polynomial of the first kind).
!!
!! komega_kpm_init / _update / _finalize compute the moments. Their state is
!! in this module only: they do not use komega_parameter, so that they can be
!! used while one of the shifted solvers is active (but only one set of
!! moments at a time; per thread with __KOMEGA_THREAD).
!! komega_kpm_dos and komega_kpm_green have no state and do not communicate.
!! Only BLAS is needed.
!!
MODULE komega_kpm
  !
  IMPLICIT NONE
  !
  PRIVATE
  !
  PUBLIC komega_kpm_init, komega_kpm_update, komega_kpm_finalize, &
  &      komega_kpm_dos, komega_kpm_green
  !
  REAL(8),PARAMETER :: pi = 3.14159265358979323846d0
  !
  INTEGER,SAVE :: &
  & kpm_comm = 0,    & !< Communicator for MPI
  & kpm_ndim = 0,    & !< Dimension of the vectors (of this process)
  & kpm_nl = 0,      & !< Number of the projection vectors
  & kpm_nmom = 0,    & !< Number of the moments
  & kpm_iter = 0,    & !< Number of the calls of komega_kpm_update
  & kpm_nstored = 0, & !< Number of the moments stored so far
  & kpm_iexp = 0       !< The vectors are those of r / 2**kpm_iexp
  !
  LOGICAL,SAVE :: &
  & kpm_linit = .FALSE.,   & !< Between komega_kpm_init and komega_kpm_finalize
  & kpm_ldone = .FALSE.,   & !< All the moments are stored, or it failed
  & kpm_ldouble = .FALSE., & !< Two moments from each vector (l = r)
  & kpm_lmpi = .FALSE.       !< Use MPI or not
  !
  REAL(8),SAVE :: &
  & kpm_a = 1d0,   & !< Half width of the scaled interval
  & kpm_b = 0d0,   & !< Center of the interval
  & kpm_norm0 = 0d0  !< Squared norm of the (scaled) right-hand side
  !
  COMPLEX(8),SAVE :: &
  & kpm_mu0 = (0d0, 0d0), & !< <v_0|v_0> (for the doubling)
  & kpm_mu1 = (0d0, 0d0)    !< <v_0|v_1>
  !
  COMPLEX(8),ALLOCATABLE,SAVE :: &
  & kpm_vold(:) !< The previous Chebyshev vector
  !
#if defined(__KOMEGA_THREAD)
  !$OMP THREADPRIVATE(kpm_comm, kpm_ndim, kpm_nl, kpm_nmom, kpm_iter, &
  !$OMP &             kpm_nstored, kpm_iexp, kpm_linit, kpm_ldone, &
  !$OMP &             kpm_ldouble, kpm_lmpi, kpm_a, kpm_b, kpm_norm0, &
  !$OMP &             kpm_mu0, kpm_mu1, kpm_vold)
#endif
  !
CONTAINS
!>
!! Scaling of the energy: a = (emax - emin) (1 + margin) / 2,
!! b = (emax + emin) / 2. lvalid = .FALSE. unless emin < emax, margin >= 0,
!! all are finite, and a, 2 / a and 2 b / a are finite and a > 0.
!!
SUBROUTINE komega_kpm_scale(emin, emax, margin, a, b, lvalid)
  !
  IMPLICIT NONE
  !
  REAL(8),INTENT(IN) :: emin, emax, margin
  REAL(8),INTENT(OUT) :: a, b
  LOGICAL,INTENT(OUT) :: lvalid
  !
  a = 1d0
  b = 0d0
  lvalid = ABS(emin) <= HUGE(0d0) .AND. ABS(emax) <= HUGE(0d0) &
  &        .AND. ABS(margin) <= HUGE(0d0)
  IF(lvalid) lvalid = emin < emax .AND. margin >= 0d0
  IF(.NOT. lvalid) RETURN
  !
  ! (halved first: emax - emin can overflow)
  !
  a = (0.5d0 * emax - 0.5d0 * emin) * (1d0 + margin)
  b = 0.5d0 * emax + 0.5d0 * emin
  lvalid = a > 0d0 .AND. a <= HUGE(0d0)
  IF(lvalid) lvalid = ABS(2d0 / a) <= HUGE(0d0) .AND. ABS(2d0 * (b / a)) <= HUGE(0d0)
  IF(.NOT. lvalid) THEN
     a = 1d0
     b = 0d0
  END IF
  !
END SUBROUTINE komega_kpm_scale
!>
!! Damping factors g(0:nmom-1) of the kernel.
!! kernel = 0: none (g = 1); 1: Jackson; 2: Lorentz with lambda = kparam.
!! lvalid = .FALSE. for another kernel, or unless lambda > 0 and finite.
!!
SUBROUTINE komega_kpm_kernel(nmom, kernel, kparam, g, lvalid)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(IN) :: nmom, kernel
  REAL(8),INTENT(IN) :: kparam
  REAL(8),INTENT(OUT) :: g(0:nmom-1)
  LOGICAL,INTENT(OUT) :: lvalid
  !
  INTEGER :: imom
  REAL(8) :: q, t, u
  !
  lvalid = .TRUE.
  g(0:nmom-1) = 1d0
  !
  IF(kernel == 0) THEN
     CONTINUE
  ELSE IF(kernel == 1) THEN
     !
     ! Jackson: [(N - n + 1) cos(q n) + sin(q n) cot(q)] / (N + 1),
     ! q = pi / (N + 1)
     !
     q = pi / (DBLE(nmom) + 1d0)
     DO imom = 0, nmom - 1
        g(imom) = ((DBLE(nmom) - DBLE(imom) + 1d0) * COS(q * DBLE(imom)) &
        &          + SIN(q * DBLE(imom)) * COS(q) / SIN(q)) / (DBLE(nmom) + 1d0)
     END DO
  ELSE IF(kernel == 2) THEN
     !
     ! Lorentz: sinh[lambda (1 - n / N)] / sinh(lambda)
     ! = exp(- lambda n / N) f(lambda (1 - n / N)) / f(lambda),
     ! f(u) = 1 - exp(- 2 u), which neither overflows for a large lambda nor
     ! loses digits for a small one (komega_kpm_expdiff). Below 2**(-30)
     ! the factor equals its limit 1 - n / N to the rounding error
     ! (the relative difference is less than lambda**2 / 6).
     !
     lvalid = kparam > 0d0 .AND. kparam <= HUGE(0d0)
     IF(.NOT. lvalid) RETURN
     DO imom = 0, nmom - 1
        t = DBLE(imom) / DBLE(nmom)
        u = DBLE(nmom - imom) / DBLE(nmom)
        IF(kparam < SCALE(1d0, -30)) THEN
           g(imom) = u
        ELSE
           g(imom) = EXP(- kparam * t) * (komega_kpm_expdiff(kparam * u) &
           &                              / komega_kpm_expdiff(kparam))
        END IF
     END DO
  ELSE
     lvalid = .FALSE.
  END IF
  !
END SUBROUTINE komega_kpm_kernel
!>
!! 1 - exp(- 2 u) for u >= 0, without the cancellation at a small u
!!
FUNCTION komega_kpm_expdiff(u) RESULT(f)
  !
  IMPLICIT NONE
  !
  REAL(8),INTENT(IN) :: u
  REAL(8) :: f
  !
  IF(u < 1d0) THEN
     f = 2d0 * EXP(- u) * SINH(u)
  ELSE
     f = 1d0 - EXP(- 2d0 * u)
  END IF
  !
END FUNCTION komega_kpm_expdiff
!>
!! x * 2**iexp for a complex number (exact unless it overflows or underflows)
!!
FUNCTION komega_kpm_zscale(x, iexp) RESULT(y)
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: x
  INTEGER,INTENT(IN) :: iexp
  COMPLEX(8) :: y
  !
  y = CMPLX(SCALE(DBLE(x), iexp), SCALE(AIMAG(x), iexp), KIND(0d0))
  !
END FUNCTION komega_kpm_zscale
!>
!! Record a failure: the iteration must stop
!!
SUBROUTINE komega_kpm_set_failure(status, code)
  !
  IMPLICIT NONE
  !
  INTEGER,INTENT(OUT) :: status(3)
  INTEGER,INTENT(IN) :: code
  !
  kpm_ldone = .TRUE.
  status(1) = - kpm_iter
  status(2) = code
  status(3) = kpm_nstored
  !
END SUBROUTINE komega_kpm_set_failure
!>
!! Start the computation of the moments.
!!
!! v2 : the right-hand side r on entry. On exit r / 2**k, k being the binary
!!      exponent of its largest element (over all the processes; |Re| and
!!      |Im| separately), so that the largest element is in [1/2, 1): every
!!      product H v2 which the caller computes afterwards is that of a vector
!!      of this size, and the inner products neither overflow nor underflow.
!!      The exponent is kept, and the moments are those of r itself.
!!      v2 is not changed if the routine fails.
!! status(1): 0, or -1 if it failed.
!! status(2): 0 success, 1 invalid argument (on any of the processes),
!!            3 NaN or Inf in v2 (on any of the processes),
!!            4 called twice without komega_kpm_finalize (on any of the
!!              processes; the computation in progress is not disturbed).
!! status(3): 0.
!!
!! In an MPI program this routine, komega_kpm_update and komega_kpm_finalize
!! are collective: all the processes of the communicator must call them in
!! the same order.
!!
SUBROUTINE komega_kpm_init(ndim0, nl0, nmom0, emin, emax, margin, idouble, &
&                          v2, status, comm0) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_math, ONLY : komega_all_comm, komega_zabsmax_comm, komega_isfinite
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: ndim0, nl0, nmom0, idouble
  REAL(C_DOUBLE),INTENT(IN) :: emin, emax, margin
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v2(*)
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  INTEGER(C_INT),INTENT(IN),OPTIONAL :: comm0
  !
  LOGICAL :: lvalid, lfree, lmpi0
  INTEGER :: comm1, ii, iexp
  REAL(8) :: a, b, rmax
  !
  status(1:3) = 0
  !
  comm1 = 0
  IF(PRESENT(comm0)) comm1 = comm0
  lmpi0 = .FALSE.
#if defined(__MPI)
  IF(PRESENT(comm0)) lmpi0 = .TRUE.
#endif
  !
  ! Already started on one of the processes: all of them refuse, before any
  ! other reduction, and nothing is changed
  !
  lfree = .NOT. kpm_linit
  lfree = komega_all_comm(lfree, lmpi0, comm1)
  IF(.NOT. lfree) THEN
     status(1) = -1
     status(2) = 4
     RETURN
  END IF
  !
  CALL komega_kpm_scale(emin, emax, margin, a, b, lvalid)
  IF(ndim0 < 0 .OR. nl0 < 1 .OR. nmom0 < 1) lvalid = .FALSE.
  IF(idouble /= 0 .AND. idouble /= 1) lvalid = .FALSE.
  !
  ! The size nl * nmom of the array of the moments must be an integer
  !
  IF(lvalid) THEN
     IF(nl0 > HUGE(1) / nmom0) lvalid = .FALSE.
  END IF
  !
  ! Two moments from each vector: only for l = r, and they come in pairs
  !
  IF(idouble == 1) THEN
     IF(nl0 /= 1 .OR. MOD(nmom0, 2) /= 0) lvalid = .FALSE.
  END IF
  !
  ! ndim can differ between the processes: they must agree on the failure
  !
  lvalid = komega_all_comm(lvalid, lmpi0, comm1)
  IF(.NOT. lvalid) THEN
     status(1) = -1
     status(2) = 1
     RETURN
  END IF
  !
  ! The right-hand side is divided by a power of two near its largest
  ! element (reduced over the processes: they agree on k and on the failure)
  !
  rmax = komega_zabsmax_comm(ndim0, v2, lmpi0, comm1)
  IF(.NOT. komega_isfinite(rmax)) THEN
     status(1) = -1
     status(2) = 3
     RETURN
  END IF
  iexp = 0
  IF(rmax > 0d0) iexp = EXPONENT(rmax)
  DO ii = 1, ndim0
     v2(ii) = komega_kpm_zscale(v2(ii), - iexp)
  END DO
  !
  kpm_comm = comm1
  kpm_lmpi = lmpi0
  kpm_ndim = ndim0
  kpm_nl = nl0
  kpm_nmom = nmom0
  kpm_ldouble = (idouble == 1)
  kpm_a = a
  kpm_b = b
  kpm_iter = 0
  kpm_nstored = 0
  kpm_iexp = iexp
  kpm_norm0 = 0d0
  kpm_mu0 = CMPLX(0d0, 0d0, KIND(0d0))
  kpm_mu1 = CMPLX(0d0, 0d0, KIND(0d0))
  kpm_ldone = .FALSE.
  ALLOCATE(kpm_vold(kpm_ndim))
  kpm_vold(1:kpm_ndim) = CMPLX(0d0, 0d0, KIND(0d0))
  kpm_linit = .TRUE.
  !
END SUBROUTINE komega_kpm_init
!>
!! One step: store the moment(s) of the Chebyshev vector v2 = v_n and
!! replace v2 by the next vector v_(n+1).
!!
!! v12   : H v2 on entry. Not referenced when no further vector is needed
!!         (the last call without the doubling). It is not changed.
!! v2    : the vector returned by komega_kpm_init at the first call;
!!         afterwards the vector returned by the previous call. On exit the
!!         next vector to multiply by H. The vectors are the Chebyshev
!!         vectors of r / 2**k (see komega_kpm_init).
!! v_l   : <l_a|v2> (a = 1, ..., nl) on entry, for v2 as it is on entry
!!         (i.e. of the scaled vectors; the moments stored in mu are those
!!         of r itself). Not referenced with the doubling.
!! mu    : mu(1:nl, n+1) is stored; with the doubling mu(1, 2n+1) and
!!         mu(1, 2n+2).
!! status(1): number of the calls so far; negative when the caller must stop
!!            (all the moments are stored, or a failure).
!! status(2): 0 success,
!!            2 the norm of the Chebyshev vector exceeds that of r: H has an
!!              eigenvalue outside the interval given to komega_kpm_init
!!              (a heuristic which catches a divergence, not a verification
!!              of the bounds: an eigenvalue outside with a small weight in
!!              r can spoil the higher moments while the norm is still
!!              smaller than that of r),
!!            3 NaN or Inf (in the vectors, in v_l or in a moment),
!!            4 called before komega_kpm_init or after the end. This is
!!              decided by each process for itself, without a reduction: the
!!              processes must call the routines in the same order.
!! status(3): number of the moments stored in mu so far (they are valid
!!            also after a failure).
!!
SUBROUTINE komega_kpm_update(v12, v2, v_l, mu, status) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_math, ONLY : komega_zdotc_comm, komega_all_comm, &
  &                       komega_finite_c, komega_isfinite
  !
  IMPLICIT NONE
  !
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v12(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: v2(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: v_l(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(INOUT) :: mu(*)
  INTEGER(C_INT),INTENT(OUT) :: status(3)
  !
  INTEGER :: nn, ii, il, ioff
  LOGICAL :: lnext, lfinite
  REAL(8) :: c1, c2, c3
  COMPLEX(8) :: d0, d1, m0, m1, vnew
  !
  IF(.NOT. kpm_linit .OR. kpm_ldone) THEN
     status(1) = - MAX(kpm_iter, 1)
     status(2) = 4
     status(3) = kpm_nstored
     RETURN
  END IF
  !
  ! nn: index of the vector in v2 (v2 = v_nn)
  !
  nn = kpm_iter
  kpm_iter = kpm_iter + 1
  status(1) = kpm_iter
  status(2) = 0
  status(3) = kpm_nstored
  !
  ! Is the next vector needed ?
  !
  lnext = kpm_ldouble .OR. (nn + 1 < kpm_nmom)
  !
  ! |T_n(x)| <= 1 in [-1, 1]: the norm of v_n cannot exceed that of r unless
  ! an eigenvalue is outside the interval, where T_n grows exponentially.
  ! (The converse does not hold: status 0 does not prove that the bounds
  ! are right.)
  !
  d0 = komega_zdotc_comm(kpm_ndim, v2, v2, kpm_lmpi, kpm_comm)
  IF(.NOT. komega_isfinite(d0)) THEN
     CALL komega_kpm_set_failure(status, 3)
     RETURN
  END IF
  IF(nn == 0) THEN
     kpm_norm0 = DBLE(d0)
  ELSE IF(DBLE(d0) > kpm_norm0 * (1d0 + SQRT(EPSILON(1d0)))) THEN
     CALL komega_kpm_set_failure(status, 2)
     RETURN
  END IF
  !
  ioff = kpm_nl * nn
  IF(.NOT. kpm_ldouble) THEN
     !
     ! v_l is that of the scaled vectors. It can differ between the
     ! processes: they must agree on the failure.
     !
     DO il = 1, kpm_nl
        mu(ioff + il) = komega_kpm_zscale(v_l(il), kpm_iexp)
     END DO
     lfinite = komega_finite_c(kpm_nl, mu(ioff+1:ioff+kpm_nl))
     lfinite = komega_all_comm(lfinite, kpm_lmpi, kpm_comm)
     IF(.NOT. lfinite) THEN
        mu(ioff+1:ioff+kpm_nl) = CMPLX(0d0, 0d0, KIND(0d0))
        CALL komega_kpm_set_failure(status, 3)
        RETURN
     END IF
     kpm_nstored = nn + 1
     status(3) = kpm_nstored
  END IF
  !
  ! v_(n+1) = 2 H~ v_n - v_(n-1)  (v_1 = H~ v_0),  H~ = (H - b) / a
  !
  IF(lnext) THEN
     IF(nn == 0) THEN
        c1 = 1d0 / kpm_a
        c2 = kpm_b / kpm_a
        c3 = 0d0
     ELSE
        c1 = 2d0 / kpm_a
        c2 = 2d0 * (kpm_b / kpm_a)
        c3 = 1d0
     END IF
     DO ii = 1, kpm_ndim
        vnew = c1 * v12(ii) - c2 * v2(ii) - c3 * kpm_vold(ii)
        kpm_vold(ii) = v2(ii)
        v2(ii) = vnew
     END DO
  END IF
  !
  ! Doubling: with T_m T_n = (T_(m+n) + T_|m-n|) / 2 and a Hermitian H,
  ! mu_(2n) = 2 <v_n|v_n> - mu_0, mu_(2n+1) = 2 <v_n|v_(n+1)> - mu_1.
  !
  IF(kpm_ldouble) THEN
     d1 = komega_zdotc_comm(kpm_ndim, kpm_vold, v2, kpm_lmpi, kpm_comm)
     IF(nn == 0) THEN
        kpm_mu0 = d0
        kpm_mu1 = d1
     END IF
     m0 = komega_kpm_zscale(2d0 * d0 - kpm_mu0, 2 * kpm_iexp)
     m1 = komega_kpm_zscale(2d0 * d1 - kpm_mu1, 2 * kpm_iexp)
     IF(.NOT. (komega_isfinite(m0) .AND. komega_isfinite(m1))) THEN
        CALL komega_kpm_set_failure(status, 3)
        RETURN
     END IF
     mu(2*nn+1) = m0
     mu(2*nn+2) = m1
     kpm_nstored = 2 * nn + 2
     status(3) = kpm_nstored
  END IF
  !
  IF(kpm_nstored >= kpm_nmom) THEN
     kpm_ldone = .TRUE.
     status(1) = - kpm_iter
  END IF
  !
END SUBROUTINE komega_kpm_update
!>
!! Release the work vector. It can be called at any time.
!!
SUBROUTINE komega_kpm_finalize() BIND(C)
  !
  IMPLICIT NONE
  !
  IF(ALLOCATED(kpm_vold)) DEALLOCATE(kpm_vold)
  kpm_linit = .FALSE.
  kpm_ldone = .FALSE.
  kpm_iter = 0
  kpm_nstored = 0
  !
END SUBROUTINE komega_kpm_finalize
!>
!! Spectral function <l_a| delta(E - H) |r> from the moments:
!!
!! dos(a,i) = [g_0 mu(a,0) + 2 sum_(n>0) g_n mu(a,n) cos(n theta)]
!!            / (pi a sin(theta)),   cos(theta) = x = (e(i) - b) / a,
!!
!! and 0 for |x| >= 1 (g_n: factors of the kernel; a, b: see the top of this
!! file). emin, emax and margin must be those given to komega_kpm_init.
!!
!! kernel : 0 none, 1 Jackson, 2 Lorentz (lambda = kparam > 0).
!! status : 0 success, 1 invalid argument, 3 NaN or Inf in mu, in e, or in
!!          the result (overflow). dos is not referenced if status = 1.
!!
SUBROUTINE komega_kpm_dos(nl, nmom, mu, emin, emax, margin, kernel, kparam, &
&                         ne, e, dos, status) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_math, ONLY : komega_finite_c, komega_finite_r
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nl, nmom, kernel, ne
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: mu(*)
  REAL(C_DOUBLE),INTENT(IN) :: emin, emax, margin, kparam, e(*)
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: dos(*)
  INTEGER(C_INT),INTENT(OUT) :: status
  !
  INTEGER :: ie, il, imom
  LOGICAL :: lvalid, lfinite
  REAL(8) :: a, b, x, theta, sint
  REAL(8),ALLOCATABLE :: g(:), c(:)
  COMPLEX(8) :: csum
  !
  status = 0
  !
  CALL komega_kpm_scale(emin, emax, margin, a, b, lvalid)
  IF(nl < 1 .OR. nmom < 1 .OR. ne < 0) lvalid = .FALSE.
  IF(lvalid) THEN
     IF(nl > HUGE(1) / nmom) lvalid = .FALSE.
  END IF
  IF(lvalid .AND. ne > 0) THEN
     IF(nl > HUGE(1) / ne) lvalid = .FALSE.
  END IF
  IF(.NOT. lvalid) THEN
     status = 1
     RETURN
  END IF
  ALLOCATE(g(0:nmom-1), c(0:nmom-1))
  CALL komega_kpm_kernel(nmom, kernel, kparam, g, lvalid)
  IF(.NOT. lvalid) THEN
     status = 1
     RETURN
  END IF
  !
  lfinite = komega_finite_r(ne, e)
  DO imom = 1, nmom
     IF(.NOT. komega_finite_c(nl, mu((imom-1)*nl+1:imom*nl))) lfinite = .FALSE.
  END DO
  IF(.NOT. lfinite) THEN
     status = 3
     dos(1:nl*ne) = CMPLX(0d0, 0d0, KIND(0d0))
     RETURN
  END IF
  !
  DO ie = 1, ne
     !
     ! (each term divided by a: e - b can overflow)
     !
     x = e(ie) / a - b / a
     IF(.NOT. (ABS(x) < 1d0)) THEN
        dos((ie-1)*nl+1:ie*nl) = CMPLX(0d0, 0d0, KIND(0d0))
        CYCLE
     END IF
     theta = ACOS(x)
     sint = SQRT((1d0 - x) * (1d0 + x))
     c(0) = g(0)
     DO imom = 1, nmom - 1
        c(imom) = 2d0 * g(imom) * COS(DBLE(imom) * theta)
     END DO
     DO il = 1, nl
        csum = CMPLX(0d0, 0d0, KIND(0d0))
        DO imom = 0, nmom - 1
           csum = csum + c(imom) * mu(imom*nl+il)
        END DO
        dos((ie-1)*nl+il) = (csum / (pi * sint)) / a
     END DO
  END DO
  !
  DO ie = 1, ne
     IF(.NOT. komega_finite_c(nl, dos((ie-1)*nl+1:ie*nl))) status = 3
  END DO
  !
END SUBROUTINE komega_kpm_dos
!>
!! Green's function <l_a| (z - H)^(-1) |r> from the moments:
!!
!! g(a,i) = (1 / (a s)) [g_0 mu(a,0) + 2 sum_(n>0) g_n mu(a,n) w^n],
!! zeta = (z(i) - b) / a, s = sqrt(zeta^2 - 1), w = zeta - s,
!!
!! with the branch of the square root for which |w| <= 1. For a real zeta
!! inside (-1, 1) it is the retarded one, z + i0 (s = i sin(theta),
!! w = exp(-i theta)), so that for real moments (e.g. l = r) - Im g / pi is
!! the result of komega_kpm_dos.
!! The sum is exact for nmom -> infinity without a kernel if the eigenvalues
!! of H are in [emin, emax]; away from this interval it converges as |w|^n,
!! and no kernel is needed.
!!
!! kernel : 0 none, 1 Jackson, 2 Lorentz (lambda = kparam > 0).
!! status : 0 success, 1 invalid argument,
!!          2 a point is at zeta = +1 or -1, where s = 0 (0 is stored there,
!!            the other points are computed),
!!          3 NaN or Inf in mu, in z, or in the result (overflow).
!!          g is not referenced if status = 1.
!!
SUBROUTINE komega_kpm_green(nl, nmom, mu, emin, emax, margin, kernel, kparam, &
&                           nz, z, g, status) BIND(C)
  !
  USE ISO_C_BINDING
  USE komega_math, ONLY : komega_finite_c
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nl, nmom, kernel, nz
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: mu(*), z(*)
  REAL(C_DOUBLE),INTENT(IN) :: emin, emax, margin, kparam
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: g(*)
  INTEGER(C_INT),INTENT(OUT) :: status
  !
  INTEGER :: iz, il, imom
  LOGICAL :: lvalid, lfinite, ledge
  REAL(8) :: a, b, x, theta
  REAL(8),ALLOCATABLE :: gk(:)
  COMPLEX(8) :: zeta, s, w, wbig, csum
  COMPLEX(8),ALLOCATABLE :: c(:)
  !
  status = 0
  !
  CALL komega_kpm_scale(emin, emax, margin, a, b, lvalid)
  IF(nl < 1 .OR. nmom < 1 .OR. nz < 0) lvalid = .FALSE.
  IF(lvalid) THEN
     IF(nl > HUGE(1) / nmom) lvalid = .FALSE.
  END IF
  IF(lvalid .AND. nz > 0) THEN
     IF(nl > HUGE(1) / nz) lvalid = .FALSE.
  END IF
  IF(.NOT. lvalid) THEN
     status = 1
     RETURN
  END IF
  ALLOCATE(gk(0:nmom-1), c(0:nmom-1))
  CALL komega_kpm_kernel(nmom, kernel, kparam, gk, lvalid)
  IF(.NOT. lvalid) THEN
     status = 1
     RETURN
  END IF
  !
  lfinite = komega_finite_c(nz, z)
  DO imom = 1, nmom
     IF(.NOT. komega_finite_c(nl, mu((imom-1)*nl+1:imom*nl))) lfinite = .FALSE.
  END DO
  IF(.NOT. lfinite) THEN
     status = 3
     g(1:nl*nz) = CMPLX(0d0, 0d0, KIND(0d0))
     RETURN
  END IF
  !
  ledge = .FALSE.
  DO iz = 1, nz
     !
     zeta = CMPLX(DBLE(z(iz)) / a - b / a, AIMAG(z(iz)) / a, KIND(0d0))
     x = DBLE(zeta)
     !
     IF(AIMAG(zeta) == 0d0 .AND. ABS(x) < 1d0) THEN
        !
        ! On the interval: the retarded branch
        !
        theta = ACOS(x)
        s = CMPLX(0d0, SQRT((1d0 - x) * (1d0 + x)), KIND(0d0))
        w = CMPLX(x, - SQRT((1d0 - x) * (1d0 + x)), KIND(0d0))
        c(0) = gk(0)
        DO imom = 1, nmom - 1
           c(imom) = 2d0 * gk(imom) &
           &       * CMPLX(COS(DBLE(imom) * theta), - SIN(DBLE(imom) * theta), KIND(0d0))
        END DO
     ELSE IF(AIMAG(zeta) == 0d0 .AND. ABS(x) == 1d0) THEN
        ledge = .TRUE.
        g((iz-1)*nl+1:iz*nl) = CMPLX(0d0, 0d0, KIND(0d0))
        CYCLE
     ELSE
        !
        ! s = sqrt(zeta^2 - 1) without the overflow of zeta^2, and the root
        ! with |zeta + s| >= 1: then w = zeta - s = 1 / (zeta + s) without
        ! cancellation.
        !
        IF(ABS(zeta) > 2d0) THEN
           s = zeta * SQRT(1d0 - (1d0 / zeta)**2)
        ELSE
           s = SQRT((zeta - 1d0) * (zeta + 1d0))
        END IF
        wbig = zeta + s
        IF(ABS(wbig) < 1d0) THEN
           s = - s
           wbig = zeta + s
        END IF
        w = 1d0 / wbig
        c(0) = gk(0)
        csum = CMPLX(1d0, 0d0, KIND(0d0))
        DO imom = 1, nmom - 1
           csum = csum * w
           c(imom) = 2d0 * gk(imom) * csum
        END DO
     END IF
     !
     DO il = 1, nl
        csum = CMPLX(0d0, 0d0, KIND(0d0))
        DO imom = 0, nmom - 1
           csum = csum + c(imom) * mu(imom*nl+il)
        END DO
        g((iz-1)*nl+il) = (csum / s) / a
     END DO
  END DO
  !
  DO iz = 1, nz
     IF(.NOT. komega_finite_c(nl, g((iz-1)*nl+1:iz*nl))) status = 3
  END DO
  IF(status == 0 .AND. ledge) status = 2
  !
END SUBROUTINE komega_kpm_green
!
END MODULE komega_kpm
