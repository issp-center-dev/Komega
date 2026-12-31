!> Smoke test of the Hamiltonian: energy of a plane wave.
PROGRAM ring
  USE ring_ham
  IMPLICIT NONE
  INTEGER, PARAMETER :: n = 10
  COMPLEX(dp) :: psi(n), hpsi(n)
  COMPLEX(dp) :: e
  INTEGER :: i
  CALL ring_init(n, 1.0_dp, 0.3_dp, 0.5_dp)
  DO i = 1, n
    psi(i) = EXP(CMPLX(0.0_dp, 2.0_dp * ACOS(-1.0_dp) * REAL(i, dp) / REAL(n, dp), dp)) &
    &        / SQRT(REAL(n, dp))
  END DO
  CALL ring_apply(psi, hpsi)
  e = DOT_PRODUCT(psi, hpsi)
  WRITE(*, '(a,i0)') "sites ", n
  WRITE(*, '(a,f16.12,a,es10.2,a)') "<k|H|k> = ", REAL(e, dp), " ", AIMAG(e), " i"
  IF (ABS(AIMAG(e)) > 1.0e-12_dp) STOP 1
END PROGRAM ring
