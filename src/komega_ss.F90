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
!> Sakurai-Sugiura method (Hankel type): eigenvalues inside a circle and
!! their weights, from the projected resolvent at the quadrature points.
!!
!! The resolvent is not computed here. The quadrature points given by
!! komega_ss_points are used as the shifts of one of the shifted solvers
!! (komega_bicg, komega_cocg), whose projected solutions x are the input of
!! komega_ss_eig. komega_ss_diagnose post-processes its result: it sums the
!! residues of the poles which lie together and gives the singular values
!! and the numerical rank of each sum.
!! This module has no state and does not communicate.
!! It needs LAPACK (zgesvd, zgeev, zgesv, dgelss) and is built into a library of
!! its own (libkomega_ss).
!!
MODULE komega_ss
  !
  IMPLICIT NONE
  !
  PRIVATE
  !
  PUBLIC komega_ss_points, komega_ss_eig, komega_ss_diagnose
  !
  REAL(8),PARAMETER :: pi = 3.14159265358979323846d0
  !
  INTERFACE
     SUBROUTINE zgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, &
     &                 work, lwork, rwork, info)
       CHARACTER(1) :: jobu, jobvt
       INTEGER :: m, n, lda, ldu, ldvt, lwork, info
       COMPLEX(8) :: a(lda,*), u(ldu,*), vt(ldvt,*), work(*)
       REAL(8) :: s(*), rwork(*)
     END SUBROUTINE zgesvd
     !
     SUBROUTINE zgeev(jobvl, jobvr, n, a, lda, w, vl, ldvl, vr, ldvr, &
     &                work, lwork, rwork, info)
       CHARACTER(1) :: jobvl, jobvr
       INTEGER :: n, lda, ldvl, ldvr, lwork, info
       COMPLEX(8) :: a(lda,*), w(*), vl(ldvl,*), vr(ldvr,*), work(*)
       REAL(8) :: rwork(*)
     END SUBROUTINE zgeev
     !
     SUBROUTINE zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
       INTEGER :: n, nrhs, lda, ldb, info
       INTEGER :: ipiv(*)
       COMPLEX(8) :: a(lda,*), b(ldb,*)
     END SUBROUTINE zgesv
     !
     SUBROUTINE dgelss(m, n, nrhs, a, lda, b, ldb, s, rcond, rank, work, &
     &                 lwork, info)
       INTEGER :: m, n, nrhs, lda, ldb, rank, lwork, info
       REAL(8) :: a(lda,*), b(ldb,*), s(*), rcond, work(*)
     END SUBROUTINE dgelss
  END INTERFACE
  !
CONTAINS
!>
!! Quadrature points on the circle: z_j = center + radius * exp(i theta_j),
!! theta_j = 2 pi (j - 1/2) / nq (j = 1, ..., nq).
!! Nothing is done if nq < 1.
!!
SUBROUTINE komega_ss_points(nq, center, radius, z) BIND(C)
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nq
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: center
  REAL(C_DOUBLE),INTENT(IN) :: radius
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: z(*)
  !
  INTEGER :: iq
  REAL(8) :: theta
  !
  DO iq = 1, nq
     theta = 2d0 * pi * (DBLE(iq) - 0.5d0) / DBLE(nq)
     z(iq) = center + radius * CMPLX(COS(theta), SIN(theta), KIND(0d0))
  END DO
  !
END SUBROUTINE komega_ss_points
!>
!! Eigenvalues of H inside the circle and their weights.
!!
!! Input: g(a,b,j) = u_a^dagger (z_j - H)^{-1} v_b at the quadrature points
!! z_j of komega_ss_points; for the right-hand side v_b, g(:,b,:) is the
!! projected solution x(1:nl,1:nq) of the shifted solver with r_l = u^dagger r.
!!
!! With zeta_j = exp(i theta_j) and xi = (lambda - center) / radius, the
!! moments M_k = (1/nq) sum_j zeta_j^(k+1) g(:,:,j)  (k = 0, ..., 2 nmom - 1)
!! are sum_i [R_i / radius / (1 + xi_i^nq)] xi_i^k, where R_i is the residue
!! of g at the eigenvalue lambda_i (for a Hermitian H,
!! R_i(a,b) = <u_a|phi_i><phi_i|v_b>). The factor 1 / (1 + xi^nq) is the
!! quadrature: about 1 inside the circle and small outside. xi_i are the
!! eigenvalues of the pencil of the block Hankel matrices
!! T0 = (M_{i+j-2}), T1 = (M_{i+j-1}) (size nl*nmom), which is reduced with
!! the singular value decomposition of T0 (singular values <= tol * largest
!! are dropped).
!!
!! status(1): 0 success; 1 invalid argument; 2 LAPACK failed;
!!            3 NaN or Inf in the input.
!! status(2): numerical rank of T0. If it equals nl*nmom, the Hankel
!!            matrices may be too small for the eigenvalues in and around
!!            the circle: increase nmom (or nl).
!!
SUBROUTINE komega_ss_eig(nq, nl, center, radius, g, nmom, tol, neig, eig, weight, status) BIND(C)
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nq, nl, nmom
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: center
  REAL(C_DOUBLE),INTENT(IN) :: radius, tol
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: g(nl,nl,nq)
  INTEGER(C_INT),INTENT(OUT) :: neig
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: eig(nl*nmom), weight(nl,nl,nl*nmom)
  INTEGER(C_INT),INTENT(OUT) :: status(2)
  !
  INTEGER :: n, n2, nrank, iq, imom, jmom, ii, jj, kk, ll, info, lwork
  INTEGER,ALLOCATABLE :: ipiv(:), idx(:)
  REAL(8) :: theta, gmax, svmin, dmax, rquery(1)
  REAL(8),ALLOCATABLE :: sv(:), rwork(:), amp(:,:), lamp(:,:), xrow(:), ycol(:), &
  &                      nmat(:,:), nrhs(:,:), nsv(:), rwork2(:)
  INTEGER,ALLOCATABLE :: irow(:), icol(:)
  COMPLEX(8) :: zeta, zpow, wtmp, wquery(1), vl(1,1)
  COMPLEX(8),ALLOCATABLE :: mom(:,:,:), t0(:,:), t1(:,:), u(:,:), vt(:,:), &
  &                         b(:,:), q(:,:), qlu(:,:), xi(:), xmat(:,:), &
  &                         lf(:,:), work(:)
  !
  neig = 0
  status(1:2) = 0
  !
  ! Arguments
  !
  IF(nq < 2 .OR. nl < 1 .OR. nmom < 1) THEN
     status(1) = 1
     RETURN
  END IF
  !
  ! (written so that NaN in radius or tol is not taken for a valid value)
  !
  IF(.NOT. (ABS(DBLE(center)) <= HUGE(0d0) .AND. ABS(AIMAG(center)) <= HUGE(0d0) &
  &         .AND. ABS(radius) <= HUGE(0d0) .AND. ABS(tol) <= HUGE(0d0))) THEN
     status(1) = 3
     RETURN
  END IF
  ! (nmom > nq / 2 instead of 2 * nmom > nq, and the bound on nl * nmom:
  ! the products below must not overflow the default integer)
  IF(nmom > nq / 2 .OR. radius <= 0d0 .OR. tol < 0d0 .OR. tol >= 1d0) THEN
     status(1) = 1
     RETURN
  END IF
  IF(nl > (HUGE(1) / 8) / nmom) THEN
     status(1) = 1
     RETURN
  END IF
  !
  n = nl * nmom
  eig(1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  weight(1:nl,1:nl,1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  !
  DO iq = 1, nq
     DO jj = 1, nl
        DO ii = 1, nl
           IF(.NOT. (ABS(DBLE(g(ii,jj,iq))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(g(ii,jj,iq))) <= HUGE(0d0))) status(1) = 3
        END DO
     END DO
  END DO
  IF(status(1) /= 0) RETURN
  !
  ! Moments
  !
  ALLOCATE(mom(nl,nl,0:2*nmom-1), t0(n,n), t1(n,n), u(n,n), vt(n,n), sv(n), &
  &        rwork(5*n), amp(nl,nl), lamp(nl,nl), xrow(nl), ycol(nl), irow(nl), icol(nl))
  !
  ! Equilibration: g(a,b,:) is multiplied by 2**(irow(a) + icol(b)), which
  ! amounts to other lengths of the vectors u_a and v_b. The eigenvalues do
  ! not depend on them and the weights are scaled back at the end, but the
  ! numerical rank is then decided for elements of the order one, whatever
  ! the lengths are. The exponents are those of the least-squares scaling
  ! (Curtis and Reid, J. Inst. Math. Appl. 10, 118 (1972)): x and y minimize
  ! the sum of (log2|g(a,b)| + x(a) + y(b))**2 over the non-zero elements,
  ! |g(a,b)| being the largest element along the quadrature points. Scaling
  ! the rows and the columns of g shifts x and y only, so that the scaled g
  ! is the same (up to the rounding of x and y to integers). Powers of two
  ! with one combined exponent neither round nor overflow on the way.
  !
  amp(1:nl,1:nl) = 0d0
  DO iq = 1, nq
     DO jj = 1, nl
        DO ii = 1, nl
           amp(ii,jj) = MAX(amp(ii,jj), ABS(DBLE(g(ii,jj,iq))), ABS(AIMAG(g(ii,jj,iq))))
        END DO
     END DO
  END DO
  DO jj = 1, nl
     DO ii = 1, nl
        IF(amp(ii,jj) > 0d0) THEN
           lamp(ii,jj) = LOG(amp(ii,jj)) / LOG(2d0)
        ELSE
           lamp(ii,jj) = 0d0
        END IF
     END DO
  END DO
  !
  ! Normal equations of the least squares, N (x, y) = rhs with
  ! N = ((row counts, P), (P^T, column counts)), P being the pattern of the
  ! non-zero elements. N is singular (x + c, y - c on each connected part
  ! of the pattern, and the zero rows and columns): the solution of the
  ! smallest norm is taken. It is computed directly, because a relaxation
  ! converges too slowly for sparse patterns.
  !
  n2 = 2 * nl
  ALLOCATE(nmat(n2,n2), nrhs(n2,1), nsv(n2))
  nmat(1:n2,1:n2) = 0d0
  nrhs(1:n2,1) = 0d0
  DO jj = 1, nl
     DO ii = 1, nl
        IF(amp(ii,jj) > 0d0) THEN
           nmat(ii,ii) = nmat(ii,ii) + 1d0
           nmat(nl+jj,nl+jj) = nmat(nl+jj,nl+jj) + 1d0
           nmat(ii,nl+jj) = 1d0
           nmat(nl+jj,ii) = 1d0
           nrhs(ii,1) = nrhs(ii,1) - lamp(ii,jj)
           nrhs(nl+jj,1) = nrhs(nl+jj,1) - lamp(ii,jj)
        END IF
     END DO
  END DO
  !
  CALL dgelss(n2, n2, 1, nmat, n2, nrhs, n2, nsv, 1d-12, ii, rquery, -1, info)
  IF(info /= 0 .OR. .NOT. (rquery(1) < DBLE(HUGE(1)))) THEN
     status(1) = 2
     RETURN
  END IF
  lwork = MAX(1, INT(rquery(1)))
  ALLOCATE(rwork2(lwork))
  CALL dgelss(n2, n2, 1, nmat, n2, nrhs, n2, nsv, 1d-12, ii, rwork2, lwork, info)
  DEALLOCATE(rwork2)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  xrow(1:nl) = nrhs(1:nl,1)
  ycol(1:nl) = nrhs(nl+1:n2,1)
  !
  ! The solution is verified with the equations themselves (the average of
  ! log2|g| + x + y over each row and over each column must vanish).
  !
  dmax = 0d0
  DO ii = 1, nl
     kk = COUNT(amp(ii,1:nl) > 0d0)
     IF(kk > 0) dmax = MAX(dmax, ABS(SUM(lamp(ii,1:nl) + xrow(ii) + ycol(1:nl), &
     &                                   MASK = amp(ii,1:nl) > 0d0)) / DBLE(kk))
  END DO
  DO jj = 1, nl
     kk = COUNT(amp(1:nl,jj) > 0d0)
     IF(kk > 0) dmax = MAX(dmax, ABS(SUM(lamp(1:nl,jj) + xrow(1:nl) + ycol(jj), &
     &                                   MASK = amp(1:nl,jj) > 0d0)) / DBLE(kk))
  END DO
  IF(.NOT. (dmax <= 1d-3 .AND. MAXVAL(ABS(xrow(1:nl))) < 1d9 .AND. &
  &         MAXVAL(ABS(ycol(1:nl))) < 1d9)) THEN
     status(1) = 2
     RETURN
  END IF
  irow(1:nl) = NINT(xrow(1:nl))
  icol(1:nl) = NINT(ycol(1:nl))
  !
  gmax = 0d0
  mom(1:nl,1:nl,0:2*nmom-1) = CMPLX(0d0, 0d0, KIND(0d0))
  DO iq = 1, nq
     theta = 2d0 * pi * (DBLE(iq) - 0.5d0) / DBLE(nq)
     zeta = CMPLX(COS(theta), SIN(theta), KIND(0d0))
     zpow = zeta
     DO jj = 1, nl
        DO ii = 1, nl
           t0(ii,jj) = CMPLX(SCALE(DBLE(g(ii,jj,iq)), irow(ii) + icol(jj)), &
           &                 SCALE(AIMAG(g(ii,jj,iq)), irow(ii) + icol(jj)), KIND(0d0))
           gmax = MAX(gmax, ABS(DBLE(t0(ii,jj))), ABS(AIMAG(t0(ii,jj))))
        END DO
     END DO
     DO imom = 0, 2 * nmom - 1
        ! (divided by nq before the summation)
        mom(1:nl,1:nl,imom) = mom(1:nl,1:nl,imom) + zpow * (t0(1:nl,1:nl) / DBLE(nq))
        zpow = zpow * zeta
     END DO
  END DO
  DO imom = 0, 2 * nmom - 1
     DO jj = 1, nl
        DO ii = 1, nl
           IF(.NOT. (ABS(DBLE(mom(ii,jj,imom))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(mom(ii,jj,imom))) <= HUGE(0d0))) status(1) = 2
        END DO
     END DO
  END DO
  IF(status(1) /= 0) RETURN
  !
  ! Block Hankel matrices
  !
  DO jmom = 1, nmom
     DO imom = 1, nmom
        t0((imom-1)*nl+1:imom*nl, (jmom-1)*nl+1:jmom*nl) = mom(1:nl,1:nl,imom+jmom-2)
        t1((imom-1)*nl+1:imom*nl, (jmom-1)*nl+1:jmom*nl) = mom(1:nl,1:nl,imom+jmom-1)
     END DO
  END DO
  !
  ! T0 = U S W^dagger (T0 is overwritten)
  !
  CALL zgesvd('S', 'S', n, n, t0, n, sv, u, n, vt, n, wquery, -1, rwork, info)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  IF(.NOT. (DBLE(wquery(1)) < DBLE(HUGE(1)))) THEN
     status(1) = 2
     RETURN
  END IF
  lwork = MAX(1, INT(DBLE(wquery(1))))
  ALLOCATE(work(lwork))
  CALL zgesvd('S', 'S', n, n, t0, n, sv, u, n, vt, n, work, lwork, rwork, info)
  DEALLOCATE(work)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  !
  nrank = 0
  !
  ! Whatever tol is, what is below the rounding error is noise: each moment
  ! has an error of about (its order + 1) * epsilon * gmax (gmax: the largest
  ! element of the equilibrated g, of the order one unless g = 0), and
  ! the norm of the Hankel matrix is at most n times that. (A resolvent
  ! without a pole near the circle gives moments which are only this error.)
  !
  svmin = MAX(tol * sv(1), DBLE(n) * DBLE(2 * nmom + 2) * EPSILON(1d0) * gmax)
  IF(sv(1) > 0d0) nrank = COUNT(sv(1:n) > svmin)
  status(2) = nrank
  IF(nrank == 0) RETURN
  !
  ! B = S^{-1/2} U^dagger T1 W S^{-1/2}
  !
  ALLOCATE(b(nrank,nrank), q(nrank,nrank), qlu(nrank,nrank), xi(nrank), &
  &        xmat(nrank,nl), lf(nl,nrank), ipiv(nrank), idx(nrank))
  b(1:nrank,1:nrank) = MATMUL(MATMUL(CONJG(TRANSPOSE(u(1:n,1:nrank))), t1(1:n,1:n)), &
  &                           CONJG(TRANSPOSE(vt(1:nrank,1:n))))
  DO jj = 1, nrank
     DO ii = 1, nrank
        ! (not SQRT(sv(ii) * sv(jj)): the product can overflow or underflow)
        b(ii,jj) = b(ii,jj) / SQRT(sv(ii)) / SQRT(sv(jj))
     END DO
  END DO
  !
  ! Eigenvalues xi and right eigenvectors Q of B
  !
  CALL zgeev('N', 'V', nrank, b, nrank, xi, vl, 1, q, nrank, wquery, -1, rwork, info)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  IF(.NOT. (DBLE(wquery(1)) < DBLE(HUGE(1)))) THEN
     status(1) = 2
     RETURN
  END IF
  lwork = MAX(1, INT(DBLE(wquery(1))))
  ALLOCATE(work(lwork))
  CALL zgeev('N', 'V', nrank, b, nrank, xi, vl, 1, q, nrank, work, lwork, rwork, info)
  DEALLOCATE(work)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  !
  ! Residues: with the rows of Q^{-1} as the left eigenvectors,
  ! R_i / radius / (1 + xi_i^nq) = [U S^{1/2} Q](1:nl,i) [Q^{-1} S^{1/2} W^dagger](i,1:nl)
  ! (a degenerate eigenvalue needs no special treatment in this form).
  !
  DO ii = 1, nrank
     xmat(ii,1:nl) = SQRT(sv(ii)) * vt(ii,1:nl)
  END DO
  qlu(1:nrank,1:nrank) = q(1:nrank,1:nrank)
  CALL zgesv(nrank, nl, qlu, nrank, ipiv, xmat, nrank, info)
  IF(info /= 0) THEN
     status(1) = 2
     RETURN
  END IF
  DO ii = 1, nrank
     u(1:nl,ii) = SQRT(sv(ii)) * u(1:nl,ii)
  END DO
  lf(1:nl,1:nrank) = MATMUL(u(1:nl,1:nrank), q(1:nrank,1:nrank))
  !
  ! Eigenvalues inside the circle, sorted by the real part (then by the
  ! imaginary part)
  !
  DO ii = 1, nrank
     IF(.NOT. (ABS(DBLE(xi(ii))) <= HUGE(0d0) .AND. ABS(AIMAG(xi(ii))) <= HUGE(0d0))) THEN
        status(1) = 2
        RETURN
     END IF
  END DO
  DO ii = 1, nrank
     IF(ABS(xi(ii)) < 1d0) THEN
        neig = neig + 1
        idx(neig) = ii
     END IF
  END DO
  DO ii = 2, neig
     kk = idx(ii)
     jj = ii - 1
     DO WHILE(jj >= 1)
        IF(.NOT. komega_ss_before(xi(kk), xi(idx(jj)))) EXIT
        idx(jj+1) = idx(jj)
        jj = jj - 1
     END DO
     idx(jj+1) = kk
  END DO
  !
  DO ii = 1, neig
     kk = idx(ii)
     eig(ii) = center + radius * xi(kk)
     DO jj = 1, nl
        ! (scaled back; the exponents of radius and of the equilibration are
        !  combined, because each alone can overflow or underflow)
        DO ll = 1, nl
           wtmp = ((lf(ll,kk) * xmat(kk,jj)) * (1d0 + xi(kk)**nq)) * FRACTION(radius)
           weight(ll,jj,ii) = CMPLX( &
           &  SCALE(DBLE(wtmp),  EXPONENT(radius) - irow(ll) - icol(jj)), &
           &  SCALE(AIMAG(wtmp), EXPONENT(radius) - irow(ll) - icol(jj)), KIND(0d0))
        END DO
     END DO
  END DO
  !
  ! Overflow in the results
  !
  DO ii = 1, neig
     IF(.NOT. (ABS(DBLE(eig(ii))) <= HUGE(0d0) .AND. ABS(AIMAG(eig(ii))) <= HUGE(0d0))) &
     &  status(1) = 2
     DO jj = 1, nl
        DO kk = 1, nl
           IF(.NOT. (ABS(DBLE(weight(kk,jj,ii))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(weight(kk,jj,ii))) <= HUGE(0d0))) status(1) = 2
        END DO
     END DO
  END DO
  IF(status(1) /= 0) THEN
     neig = 0
     eig(1:n) = CMPLX(0d0, 0d0, KIND(0d0))
     weight(1:nl,1:nl,1:n) = CMPLX(0d0, 0d0, KIND(0d0))
  END IF
  !
END SUBROUTINE komega_ss_eig
!>
!! Diagnosis of the result of komega_ss_eig: the poles which lie together
!! are gathered into clusters, and the residues of each cluster are summed
!! before their singular values and numerical rank are computed.
!!
!! A degenerate eigenvalue is returned by komega_ss_eig as several copies
!! whose residues are meaningful only as a sum. The sum over a cluster,
!! R_c(a,b) = sum_i weight(a,b,i), is for a Hermitian H
!! U^dagger P_c V (P_c: projector onto the eigenspaces of the cluster), and
!! its rank is the number of states of the cluster which the vectors u_a
!! and v_b see together: a lower bound of the degeneracy, never more
!! than nl.
!!
!! Clusters: two poles belong to the same cluster if |eig(i) - eig(j)| <=
!! dist, or if a chain of such pairs joins them (single linkage). The two
!! tolerances are separate: dist decides which poles are summed, tol
!! decides the rank of the sum.
!!
!! ceig(c): average of the poles of the cluster c, each with the Frobenius
!! norm of its residue as the weight (the plain average if all the
!! residues vanish).
!! spread(c): the largest distance between two poles of c (it exceeds dist
!! if the cluster was formed through a chain).
!! gap(c): the smallest distance between a pole of c and a pole of another
!! cluster; HUGE(1d0) (DBL_MAX) if there is no other cluster. dist is a
!! safe choice only if spread << dist << gap for all the clusters.
!!
!! sv(1:nl,c): singular values of R_c, largest first. rank(c): number of
!! them above MAX(tol, nl * epsilon) * (the largest one); 0 if R_c = 0.
!! They are those of the weights as they are given, and depend on the
!! lengths of u_a and v_b.
!!
!! status(1): 0 success; 1 invalid argument; 2 LAPACK failed or a result
!!            overflowed; 3 NaN or Inf in the input.
!! status(2): number of clusters whose spread exceeds dist.
!! Unless status(1) is 0, ncl is 0 and the output arrays are zero (they are
!! not written if nl < 1 or neig < 0).
!!
SUBROUTINE komega_ss_diagnose(nl, neig, eig, weight, dist, tol, ncl, ceig, cweight, &
&                             member, sv, rank, spread, gap, status) BIND(C)
  !
  USE ISO_C_BINDING
  !
  IMPLICIT NONE
  !
  INTEGER(C_INT),INTENT(IN) :: nl, neig
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(IN) :: eig(*), weight(nl,nl,*)
  REAL(C_DOUBLE),INTENT(IN) :: dist, tol
  INTEGER(C_INT),INTENT(OUT) :: ncl
  COMPLEX(C_DOUBLE_COMPLEX),INTENT(OUT) :: ceig(*), cweight(nl,nl,*)
  INTEGER(C_INT),INTENT(OUT) :: member(*)
  REAL(C_DOUBLE),INTENT(OUT) :: sv(nl,*)
  INTEGER(C_INT),INTENT(OUT) :: rank(*)
  REAL(C_DOUBLE),INTENT(OUT) :: spread(*), gap(*)
  INTEGER(C_INT),INTENT(OUT) :: status(2)
  !
  INTEGER :: ii, jj, kk, ll, ic, ir, jr, ifirst, iexp, info, lwork
  INTEGER,ALLOCATABLE :: root(:)
  REAL(8) :: d, smax, fsum, rquery
  REAL(8),ALLOCATABLE :: rwork(:), fnorm(:), svc(:)
  COMPLEX(8) :: wquery(1), dummy(1,1), esum
  COMPLEX(8),ALLOCATABLE :: rmat(:,:), work(:)
  !
  ncl = 0
  status(1:2) = 0
  !
  IF(nl < 1 .OR. neig < 0) THEN
     status(1) = 1
     RETURN
  END IF
  !
  CALL komega_ss_diagnose_clear()
  !
  ! Arguments (written so that NaN is not taken for a valid value)
  !
  IF(.NOT. (ABS(dist) <= HUGE(0d0) .AND. ABS(tol) <= HUGE(0d0))) THEN
     status(1) = 3
     RETURN
  END IF
  IF(dist < 0d0 .OR. tol < 0d0 .OR. tol >= 1d0) THEN
     status(1) = 1
     RETURN
  END IF
  DO ii = 1, neig
     IF(.NOT. (ABS(DBLE(eig(ii))) <= HUGE(0d0) .AND. ABS(AIMAG(eig(ii))) <= HUGE(0d0))) &
     &  status(1) = 3
     DO jj = 1, nl
        DO kk = 1, nl
           IF(.NOT. (ABS(DBLE(weight(kk,jj,ii))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(weight(kk,jj,ii))) <= HUGE(0d0))) status(1) = 3
        END DO
     END DO
  END DO
  IF(status(1) /= 0) RETURN
  IF(neig == 0) RETURN
  !
  ! Clusters (single linkage): root(i) is the smallest index of the cluster
  ! of the pole i.
  !
  ALLOCATE(root(neig), fnorm(neig), rmat(nl,nl), svc(nl), rwork(5*nl))
  DO ii = 1, neig
     root(ii) = ii
  END DO
  DO ii = 2, neig
     DO jj = 1, ii - 1
        d = komega_ss_diagnose_dist(eig(ii), eig(jj))
        IF(d <= dist) THEN
           ir = MAX(root(ii), root(jj))
           jr = MIN(root(ii), root(jj))
           IF(ir /= jr) THEN
              DO kk = 1, neig
                 IF(root(kk) == ir) root(kk) = jr
              END DO
           END IF
        END IF
     END DO
  END DO
  !
  ! The clusters are numbered in the order of their first poles
  !
  DO ii = 1, neig
     IF(root(ii) == ii) THEN
        ncl = ncl + 1
        member(ii) = ncl
     ELSE
        member(ii) = member(root(ii))
     END IF
  END DO
  !
  ! Workspace of the singular value decomposition
  !
  ! (the size is read only after a successful query, and only a positive
  !  number which fits into a default integer is accepted)
  !
  wquery(1) = CMPLX(0d0, 0d0, KIND(0d0))
  CALL zgesvd('N', 'N', nl, nl, rmat, nl, svc, dummy, 1, dummy, 1, wquery, -1, rwork, info)
  lwork = 0
  IF(info == 0) THEN
     rquery = DBLE(wquery(1))
     IF(rquery >= 1d0 .AND. rquery < DBLE(HUGE(1))) lwork = INT(rquery)
  END IF
  IF(lwork < 1) THEN
     status(1) = 2
     ncl = 0
     CALL komega_ss_diagnose_clear()
     RETURN
  END IF
  ALLOCATE(work(lwork))
  !
  DO ic = 1, ncl
     !
     ! Largest element of the residues of this cluster
     !
     smax = 0d0
     ifirst = 0
     DO ii = 1, neig
        IF(member(ii) /= ic) CYCLE
        IF(ifirst == 0) ifirst = ii
        DO jj = 1, nl
           DO kk = 1, nl
              smax = MAX(smax, ABS(DBLE(weight(kk,jj,ii))), ABS(AIMAG(weight(kk,jj,ii))))
           END DO
        END DO
     END DO
     !
     ! Frobenius norms relative to it, sum of the residues, spread and gap
     !
     fsum = 0d0
     gap(ic) = HUGE(1d0)
     DO ii = 1, neig
        IF(member(ii) /= ic) CYCLE
        fnorm(ii) = 0d0
        IF(smax > 0d0) THEN
           DO jj = 1, nl
              DO kk = 1, nl
                 fnorm(ii) = fnorm(ii) + (DBLE(weight(kk,jj,ii)) / smax)**2 &
                 &                     + (AIMAG(weight(kk,jj,ii)) / smax)**2
              END DO
           END DO
           fnorm(ii) = SQRT(fnorm(ii))
        END IF
        fsum = fsum + fnorm(ii)
        cweight(1:nl,1:nl,ic) = cweight(1:nl,1:nl,ic) + weight(1:nl,1:nl,ii)
        DO jj = 1, neig
           d = komega_ss_diagnose_dist(eig(ii), eig(jj))
           IF(member(jj) == ic) THEN
              spread(ic) = MAX(spread(ic), d)
           ELSE
              gap(ic) = MIN(gap(ic), d)
           END IF
        END DO
     END DO
     IF(spread(ic) > dist) status(2) = status(2) + 1
     !
     ! Position: the first pole plus the weighted average of the differences.
     ! The average is taken of the halves of the differences, with weights
     ! whose sum is one, and added twice: no intermediate result is outside
     ! the range of the poles, so that finite poles give a finite position.
     !
     kk = COUNT(member(1:neig) == ic)
     esum = CMPLX(0d0, 0d0, KIND(0d0))
     DO ii = 1, neig
        IF(member(ii) /= ic) CYCLE
        IF(fsum > 0d0) THEN
           esum = esum + (fnorm(ii) / fsum) * (0.5d0 * eig(ii) - 0.5d0 * eig(ifirst))
        ELSE
           esum = esum + (0.5d0 * eig(ii) - 0.5d0 * eig(ifirst)) / DBLE(kk)
        END IF
     END DO
     ceig(ic) = (eig(ifirst) + esum) + esum
     !
     ! A spread or a position beyond the largest number is an overflow
     !
     IF(.NOT. (spread(ic) <= HUGE(0d0) .AND. ABS(DBLE(ceig(ic))) <= HUGE(0d0) .AND. &
     &         ABS(AIMAG(ceig(ic))) <= HUGE(0d0))) THEN
        status(1) = 2
        EXIT
     END IF
     !
     ! Singular values of the sum, computed for elements of the order one
     !
     smax = 0d0
     DO jj = 1, nl
        DO kk = 1, nl
           IF(.NOT. (ABS(DBLE(cweight(kk,jj,ic))) <= HUGE(0d0) .AND. &
           &         ABS(AIMAG(cweight(kk,jj,ic))) <= HUGE(0d0))) status(1) = 2
           smax = MAX(smax, ABS(DBLE(cweight(kk,jj,ic))), ABS(AIMAG(cweight(kk,jj,ic))))
        END DO
     END DO
     IF(status(1) /= 0) EXIT
     IF(.NOT. smax > 0d0) CYCLE
     iexp = EXPONENT(smax)
     DO jj = 1, nl
        DO kk = 1, nl
           rmat(kk,jj) = CMPLX(SCALE(DBLE(cweight(kk,jj,ic)), -iexp), &
           &                   SCALE(AIMAG(cweight(kk,jj,ic)), -iexp), KIND(0d0))
        END DO
     END DO
     CALL zgesvd('N', 'N', nl, nl, rmat, nl, svc, dummy, 1, dummy, 1, work, lwork, rwork, info)
     IF(info /= 0) THEN
        status(1) = 2
        EXIT
     END IF
     IF(svc(1) > 0d0) rank(ic) = COUNT(svc(1:nl) > MAX(tol, DBLE(nl) * EPSILON(1d0)) * svc(1))
     DO ll = 1, nl
        sv(ll,ic) = SCALE(svc(ll), iexp)
        IF(.NOT. ABS(sv(ll,ic)) <= HUGE(0d0)) status(1) = 2
     END DO
     IF(status(1) /= 0) EXIT
     !
  END DO
  !
  IF(status(1) /= 0) THEN
     ncl = 0
     status(2) = 0
     CALL komega_ss_diagnose_clear()
  END IF
  !
CONTAINS
  !
  !
  ! Distance of two poles. The difference is used as it is (exact for
  ! close poles, also for subnormal numbers) unless it overflows; then the
  ! distance is computed from the halves (it can still be infinite).
  !
  FUNCTION komega_ss_diagnose_dist(ea, eb) RESULT(dd)
    !
    COMPLEX(8),INTENT(IN) :: ea, eb
    REAL(8) :: dd
    !
    dd = ABS(ea - eb)
    IF(.NOT. dd <= HUGE(0d0)) dd = 2d0 * ABS(0.5d0 * ea - 0.5d0 * eb)
    !
  END FUNCTION komega_ss_diagnose_dist
  !
  SUBROUTINE komega_ss_diagnose_clear()
    !
    INTEGER :: i0
    !
    DO i0 = 1, neig
       ceig(i0) = CMPLX(0d0, 0d0, KIND(0d0))
       cweight(1:nl,1:nl,i0) = CMPLX(0d0, 0d0, KIND(0d0))
       member(i0) = 0
       sv(1:nl,i0) = 0d0
       rank(i0) = 0
       spread(i0) = 0d0
       gap(i0) = 0d0
    END DO
    !
  END SUBROUTINE komega_ss_diagnose_clear
  !
END SUBROUTINE komega_ss_diagnose
!>
!! Order of the output: smaller real part first, then smaller imaginary part
!!
LOGICAL FUNCTION komega_ss_before(a, b)
  !
  IMPLICIT NONE
  !
  COMPLEX(8),INTENT(IN) :: a, b
  !
  IF(DBLE(a) /= DBLE(b)) THEN
     komega_ss_before = DBLE(a) < DBLE(b)
  ELSE
     komega_ss_before = AIMAG(a) < AIMAG(b)
  END IF
  !
END FUNCTION komega_ss_before
!
END MODULE komega_ss
