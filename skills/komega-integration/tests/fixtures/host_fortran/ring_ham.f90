!> Tight-binding ring threaded by a magnetic flux, with on-site energies:
!>   H = - t sum_i ( e^{i phi} c^+_{i+1} c_i + e^{-i phi} c^+_i c_{i+1} )
!>       + sum_i eps_i c^+_i c_i ,   site nsite+1 = site 1
MODULE ring_ham
  IMPLICIT NONE
  INTEGER, PARAMETER :: dp = KIND(1.0d0)
  INTEGER :: nsite = 0
  REAL(dp) :: hopping = 1.0_dp
  REAL(dp) :: phase = 0.0_dp
  REAL(dp), ALLOCATABLE :: eps(:)
CONTAINS
  !> Set the size and the parameters; eps_i = w cos(2 pi i / 3)
  SUBROUTINE ring_init(n, t, phi, w)
    INTEGER, INTENT(IN) :: n
    REAL(dp), INTENT(IN) :: t, phi, w
    INTEGER :: i
    nsite = n
    hopping = t
    phase = phi
    IF (ALLOCATED(eps)) DEALLOCATE(eps)
    ALLOCATE(eps(n))
    DO i = 1, n
      eps(i) = w * COS(2.0_dp * ACOS(-1.0_dp) * REAL(i, dp) / 3.0_dp)
    END DO
  END SUBROUTINE ring_init
  !> hpsi = H psi
  SUBROUTINE ring_apply(psi, hpsi)
    COMPLEX(dp), INTENT(IN) :: psi(nsite)
    COMPLEX(dp), INTENT(OUT) :: hpsi(nsite)
    COMPLEX(dp) :: fwd
    INTEGER :: i, ip, im
    fwd = -hopping * EXP(CMPLX(0.0_dp, phase, dp))
    DO i = 1, nsite
      ip = MOD(i, nsite) + 1
      im = MOD(i - 2 + nsite, nsite) + 1
      ! <i|H|i-1> = -t e^{i phi},  <i|H|i+1> = -t e^{-i phi}
      hpsi(i) = fwd * psi(im) + CONJG(fwd) * psi(ip) + eps(i) * psi(i)
    END DO
  END SUBROUTINE ring_apply
END MODULE ring_ham
