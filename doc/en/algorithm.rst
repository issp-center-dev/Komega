.. _algorithm:

Algorithm
=========

Four shifted solvers are available. Select a solver according to matrix
symmetry and shift type:

-  General complex :math:`H` and complex shifts: Shifted BiCG :ref:`[1] <ref>`.
-  Complex symmetric :math:`H^T=H` (including real symmetric matrices)
   and complex shifts: Shifted COCG.
-  Hermitian matrix and real shifts: Shifted CG (complex vectors).
-  Real symmetric matrix and real shifts: Shifted CG (real vectors).

For BiCG the caller supplies both :math:`Hv` and :math:`H^\dagger v`
through reverse communication. The same matrix-vector product can be used
only if :math:`H=H^\dagger`. Convergence is not guaranteed for arbitrary
non-Hermitian matrices, and breakdown is possible. Standard CG convergence
requires definiteness of the shifted system (up to an overall sign).
The ShiftK.out sample application remains restricted to Hermitian matrices.

For above methods, seed switching :ref:`[2] <ref>` is adopted.
Hereafter, the number of the left (right) side vector is
written as :math:`N_L` (:math:`N_R`).
The details of each algorithm are written as follows.

Shifted BiCG method with seed switching technique
-------------------------------------------------

:math:`G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)`

do :math:`j = 1 \cdots N_R`

   :math:`{\boldsymbol r} = {\boldsymbol \varphi_j}`,

   :math:`{\tilde {\boldsymbol r}} =` an arbitrary vector,
   :math:`{\boldsymbol r}^{\rm old} = {\tilde {\boldsymbol r}}^{\rm old} = {\bf 0}`

   :math:`p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)`

   :math:`\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0`

   do iteration

      :math:`\circ` Seed equation

      :math:`\rho^{\rm old} = \rho,\; \rho = {\tilde {\boldsymbol r}}^* \cdot {\boldsymbol r}`

      :math:`\beta = \rho / \rho^{\rm old}`

      :math:`{\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}`

      :math:`\alpha^{\rm old} = \alpha,\; \alpha = \frac{\rho}{{\tilde {\boldsymbol r}}^*\cdot{\boldsymbol q} - \beta \rho / \alpha }`

      :math:`\circ` Shifted equation

      do :math:`k = 1 \cdots N_z`

         :math:`\pi_k^{\rm new} = [1+\alpha(z_k-z_{\rm seed})]\pi_k - \frac{\alpha \beta}{\alpha^{\rm old}}(\pi_k^{\rm old} - \pi_k)`

         do :math:`i = 1 \cdots N_L`

            :math:`p_{i k} = \frac{1}{\pi_k} {\boldsymbol \varphi}_i^* \cdot {\boldsymbol r} + \frac{\pi^{\rm old}_k \pi^{\rm old}_k}{\pi_k \pi_k} \beta p_{i k}`

            :math:`G_{i j}(z_k) = G_{i j}(z_k) + \frac{\pi_k}{\pi_k^{\rm new}} \alpha p_{i k}`

            :math:`\pi_k^{\rm old} = \pi_k`, :math:`\pi_k = \pi_k^{\rm new}`

         end do :math:`i`

      end do :math:`k`

      :math:`{\boldsymbol q} = \left( 1 + \frac{\alpha \beta}{\alpha^{\rm old}} \right) {\boldsymbol r} - \alpha {\boldsymbol q} - \frac{\alpha \beta}{\alpha^{\rm old}} {\boldsymbol r}^{\rm old},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r},\; {\boldsymbol r} = {\boldsymbol q}`

      :math:`{\boldsymbol q} = (z_{\rm seed}^* {\hat I} - {\hat H}^\dagger) {\tilde {\boldsymbol r}},\; {\boldsymbol q} = \left( 1 + \frac{\alpha^* \beta^*}{\alpha^{{\rm old}*}} \right) {\tilde {\boldsymbol r}} - \alpha^* {\boldsymbol q} - \frac{\alpha^* \beta^*}{\alpha^{{\rm old} *}} {\tilde {\boldsymbol r}}^{\rm old},\; {\tilde {\boldsymbol r}}^{\rm old} = {\tilde {\boldsymbol r}},\; {\tilde {\boldsymbol r}} = {\boldsymbol q}`

      :math:`\circ` Seed switch

      Search :math:`k` which gives the smallest :math:`|\pi_k|` . :math:`\rightarrow z_{\rm seed},\; \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}`

      :math:`{\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old},\; {\tilde {\boldsymbol r}} = {\tilde {\boldsymbol r}} / \pi_{\rm seed}^*,\; {\tilde {\boldsymbol r}}^{\rm old} = {\tilde {\boldsymbol r}}^{\rm old} / \pi_{\rm seed}^{{\rm old}*}`

      :math:`\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha`, :math:`\rho = \rho / (\pi_{\rm seed}^{\rm old} \pi_{\rm seed}^{\rm old})`

      :math:`\{\pi_k = \pi_k / \pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}` (only for :math:`k` which has not converged)

      if( :math:`|{\boldsymbol r}| <` Threshold) exit

   end do iteration

end do :math:`j`

Shifted COCG method with seed switching technique
-------------------------------------------------

This method is obtained by
:math:`{\tilde {\boldsymbol r}} = {\boldsymbol r}^*,\; {\tilde {\boldsymbol r}}^{\rm old} = {\boldsymbol r}^{{\rm old}*}`
in the BiCG method.

:math:`G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)`

do :math:`j = 1 \cdots N_R`

   :math:`{\boldsymbol r} = {\boldsymbol \varphi_j}`, :math:`{\boldsymbol r}^{\rm old} = {\bf 0}`

   :math:`p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)`

   :math:`\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0`

   do iteration

      :math:`\circ` Seed equation

      :math:`\rho^{\rm old} = \rho,\; \rho = {\boldsymbol r} \cdot {\boldsymbol r}`

      :math:`\beta = \rho / \rho^{\rm old}`

      :math:`{\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}`

      :math:`\alpha^{\rm old} = \alpha,\; \alpha = \frac{\rho}{{\boldsymbol r}\cdot{\boldsymbol q} - \beta \rho / \alpha }`

      :math:`\circ` Shifted equation

      do :math:`k = 1 \cdots N_z`

         :math:`\pi_k^{\rm new} = [1+\alpha(z_k-z_{\rm seed})]\pi_k - \frac{\alpha \beta}{\alpha^{\rm old}}(\pi_k^{\rm old} - \pi_k)`

         do :math:`i = 1 \cdots N_L`

            :math:`p_{i k} = \frac{1}{\pi_k} {\boldsymbol \varphi}_i^* \cdot {\boldsymbol r} + \frac{\pi^{\rm old}_k \pi^{\rm old}_k}{\pi_k \pi_k} \beta p_{i k}`

            :math:`G_{i j}(z_k) = G_{i j}(z_k) + \frac{\pi_k}{\pi_k^{\rm new}} \alpha p_{i k}`

            :math:`\pi_k^{\rm old} = \pi_k`, :math:`\pi_k = \pi_k^{\rm new}`

         end do :math:`i`

      end do :math:`k`

      :math:`{\boldsymbol q} = \left( 1 + \frac{\alpha \beta}{\alpha^{\rm old}} \right) {\boldsymbol r} - \alpha {\boldsymbol q} - \frac{\alpha \beta}{\alpha^{\rm old}} {\boldsymbol r}^{\rm old},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r},\; {\boldsymbol r} = {\boldsymbol q}`

      :math:`\circ` Seed switch

      Search :math:`k` which gives the smallest :math:`|\pi_k|` . :math:`\rightarrow z_{\rm seed},\; \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}`
                  
      :math:`{\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old}`

      :math:`\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha`, :math:`\rho = \rho / (\pi_{\rm seed}^{\rm old} \pi_{\rm seed}^{\rm old})`

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}` (only for :math:`k` which has not converged)

      if( :math:`|{\boldsymbol r}| <` Threshold) exit

   end do iteration

end do :math:`j`

Shifted CG method with seed switching technique
-----------------------------------------------

This method is obtained by
:math:`{\tilde {\boldsymbol r}} = {\boldsymbol r},\; {\tilde {\boldsymbol r}}^{\rm old} = {\boldsymbol r}^{\rm old}`
in the BiCG method.

:math:`G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)`

do :math:`j = 1 \cdots N_R`

   :math:`{\boldsymbol r} = {\boldsymbol \varphi_j}`, :math:`{\boldsymbol r}^{\rm old} = {\bf 0}`

   :math:`p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)`

   :math:`\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0`

   do iteration

      :math:`\circ` Seed equation

      :math:`\rho^{\rm old} = \rho,\; \rho = {\boldsymbol r}^* \cdot {\boldsymbol r}`

      :math:`\beta = \rho / \rho^{\rm old}`

      :math:`{\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}`

      :math:`\alpha^{\rm old} = \alpha,\; \alpha = \frac{\rho}{{\boldsymbol r}^* \cdot {\boldsymbol q} - \beta \rho / \alpha }`

      :math:`\circ` Shifted equation

      do :math:`k = 1 \cdots N_z`

         :math:`\pi_k^{\rm new} = [1+\alpha(z_k-z_{\rm seed})]\pi_k - \frac{\alpha \beta}{\alpha^{\rm old}}(\pi_k^{\rm old} - \pi_k)`

         do :math:`i = 1 \cdots N_L`

            :math:`p_{i k} = \frac{1}{\pi_k} {\boldsymbol \varphi}_i^* \cdot {\boldsymbol r} + \left(\frac{\pi^{\rm old}_k}{\pi_k } \right)^2 \beta p_{i k}`

            :math:`G_{i j}(z_k) = G_{i j}(z_k) + \frac{\pi_k}{\pi_k^{\rm new}} \alpha p_{i k}`

            :math:`\pi_k^{\rm old} = \pi_k`, :math:`\pi_k = \pi_k^{\rm new}`

         end do :math:`i`

      end do :math:`k`

      :math:`{\boldsymbol q} = \left( 1 + \frac{\alpha \beta}{\alpha^{\rm old}} \right) {\boldsymbol r} - \alpha {\boldsymbol q} - \frac{\alpha \beta}{\alpha^{\rm old}} {\boldsymbol r}^{\rm old},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r},\; {\boldsymbol r} = {\boldsymbol q}`

      :math:`\circ` Seed switch

      Search :math:`k` which gives the minimum value of :math:`|\pi_k|` . :math:`\rightarrow z_{\rm seed},\; \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}`

      :math:`{\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old}`

      :math:`\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha`, :math:`\rho = \rho / {\pi_{\rm seed}^{\rm old}}^2`

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old}/\pi_{\rm seed}^{\rm old}\}` (only for :math:`k` which has not converged)

      if( :math:`|{\boldsymbol r}| <` Threshold) exit

   end do iteration

end do :math:`j`


.. _ssalgorithm:

Sakurai-Sugiura method
----------------------

The projected resolvent obtained by the shifted solvers,

.. math::

   G_{ab}(z) = {\boldsymbol u}_a^\dagger (z - {\hat H})^{-1} {\boldsymbol v}_b
   = \sum_i \frac{R^{(i)}_{ab}}{z - \lambda_i},

has its poles at the eigenvalues :math:`\lambda_i` of :math:`{\hat H}`
(:math:`R^{(i)}_{ab} = \langle {\boldsymbol u}_a | \phi_i \rangle \langle \phi_i | {\boldsymbol v}_b \rangle`
for a Hermitian :math:`{\hat H}`).
The Sakurai-Sugiura method extracts the poles inside a circle
(center :math:`\gamma`, radius :math:`\rho`) from the moments of :math:`G` on the circle.
With the :math:`n_q` quadrature points :math:`z_j = \gamma + \rho \zeta_j`,
:math:`\zeta_j = \exp[2 \pi i (j - 1/2) / n_q]`, the moments are

.. math::

   M_k = \frac{1}{n_q} \sum_{j=1}^{n_q} \zeta_j^{k+1} G(z_j)
   = \sum_i \frac{R^{(i)}}{\rho (1 + \xi_i^{n_q})} \xi_i^k
   \qquad (k = 0, \ldots, 2 m - 1),

where :math:`\xi_i = (\lambda_i - \gamma) / \rho`.
The factor :math:`1/(1 + \xi_i^{n_q})` comes from the quadrature;
it is almost 1 inside the circle and decays outside.
:math:`\xi_i` are the eigenvalues of the pencil of the (block) Hankel matrices

.. math::

   T_0 = (M_{i+j-2})_{i,j=1}^m, \qquad T_1 = (M_{i+j-1})_{i,j=1}^m,
   \qquad T_1 {\boldsymbol y} = \xi T_0 {\boldsymbol y} .

In the program the rows and the columns of :math:`g` are first multiplied by powers of two
so that its non-zero elements are of the order one
(the least-squares scaling of A. R. Curtis and J. K. Reid, J. Inst. Math. Appl. **10**, 118 (1972); this corresponds to other lengths of
:math:`{\boldsymbol u}_a` and :math:`{\boldsymbol v}_b` and is undone in the weights),
so that the following truncation does not depend on these lengths.
:math:`T_0` is truncated with its singular value decomposition
:math:`T_0 \approx U \Sigma W^\dagger`, and the eigenvalues :math:`\xi_i` and the
right eigenvectors :math:`Q` of :math:`\Sigma^{-1/2} U^\dagger T_1 W \Sigma^{-1/2}` are computed.
Those with :math:`|\xi_i| < 1` give :math:`\lambda_i = \gamma + \rho \xi_i`, and

.. math::

   R^{(i)} = \rho (1 + \xi_i^{n_q})
   \left[ U \Sigma^{1/2} Q \right]_{1:n_l, i} \left[ Q^{-1} \Sigma^{1/2} W^\dagger \right]_{i, 1:n_l} .

The accuracy of the eigenvalues depends on the conditioning of these matrices.
For :math:`n_l = 1` and :math:`n` eigenvalues with a weight, the expression of :math:`M_k` above gives

.. math::

   T_0 = V D V^T, \qquad T_1 = V D \Xi V^T, \qquad
   V_{ki} = \xi_i^{k-1} \quad (k = 1, \ldots, m; \; i = 1, \ldots, n),

   D = {\rm diag} \left[ \frac{R^{(i)}}{\rho (1 + \xi_i^{n_q})} \right], \qquad
   \Xi = {\rm diag} (\xi_i)

with the :math:`m \times n` Vandermonde matrix :math:`V` of the :math:`\xi_i`
(:math:`V^T` is the transpose, without complex conjugation).
For :math:`n_l > 1` and a simple eigenvalue,
:math:`R^{(i)} = {\boldsymbol a}^{(i)} {\boldsymbol b}^{(i)\dagger}`
(:math:`a^{(i)}_a = \langle {\boldsymbol u}_a | \phi_i \rangle` and
:math:`b^{(i)}_b = \langle {\boldsymbol v}_b | \phi_i \rangle` for a Hermitian :math:`{\hat H}`),
and the columns of :math:`V` are replaced by their Kronecker products with these vectors,

.. math::

   T_0 = \sum_{i=1}^{n} \frac{1}{\rho (1 + \xi_i^{n_q})}
   \left( {\boldsymbol w}_i \otimes {\boldsymbol a}^{(i)} \right)
   \left( {\boldsymbol w}_i \otimes {\boldsymbol b}^{(i)*} \right)^T ,
   \qquad {\boldsymbol w}_i = (1, \xi_i, \ldots, \xi_i^{m-1})^T

(with :math:`T_1` having the additional factor :math:`\xi_i` in the sum).
For a Hermitian matrix and a circle with a real center the nodes :math:`\xi_i` are real.
The condition number of a square Vandermonde matrix with real nodes
which are all positive or placed symmetrically about the origin
grows at least exponentially with the number of nodes
[W. Gautschi and G. Inglese, Numer. Math. **52**, 241 (1988)].
This result does not cover every case met here
(:math:`V` is rectangular, and the nodes can have both signs without being symmetric);
we take it as the reason to expect, not as a proof,
that the errors of the :math:`\xi_i` computed from the rounded moments grow
quickly with the number of eigenvalues in the circle, and more so for small weights in :math:`D`
and for nodes close to each other.
With :math:`n_l` channels the same number of eigenvalues can be represented with
:math:`1/n_l` of the powers, provided that the vectors :math:`{\boldsymbol a}^{(i)}`, :math:`{\boldsymbol b}^{(i)}`
of different eigenvalues are independent enough:
channels with the same or proportional vectors :math:`{\boldsymbol u}_a` add nothing.
The errors measured for a model are listed in the remarks of :ref:`ss`; they agree with this picture,
but they are measurements and not bounds.
There, increasing :math:`n_q` or :math:`m` or changing the cut-off of the singular values
did not recover the accuracy, as expected if the loss comes from the moments :math:`M_k` themselves
and not from the quadrature.

A degenerate eigenvalue :math:`E` of a Hermitian :math:`{\hat H}` with the eigenvectors
:math:`\phi_1, \ldots, \phi_d` contributes one pole with the residue

.. math::

   R_E = U^\dagger {\hat P}_E V, \qquad {\hat P}_E = \sum_{k=1}^{d} | \phi_k \rangle \langle \phi_k |,
   \qquad U = ({\boldsymbol u}_1, \ldots, {\boldsymbol u}_{n_l}), \quad
   V = ({\boldsymbol v}_1, \ldots, {\boldsymbol v}_{n_l}) .

The block Hankel pencil represents it by :math:`r = {\rm rank}\, R_E` eigenvalues at (numerically almost) the same place,
whose residues are rank-one matrices: they depend on the basis chosen in the eigenspace by the rounding errors,
and only their sum :math:`R_E` is defined.
``komega_ss_diagnose`` (:ref:`ssdiagnose`) gathers the computed poles closer than a given distance, sums their residues
and computes the singular values of the sum.
Three numbers must be kept apart:

-  the degeneracy :math:`d`, a property of :math:`{\hat H}`;
-  the rank of the residue, :math:`r = {\rm rank}(U^\dagger {\hat P}_E V) \le \min(d, n_l)`:
   the number of states of the eigenspace which are seen from both sides.
   :math:`r < d` whenever :math:`n_l < d`, when some states are orthogonal to the vectors,
   or when the projections :math:`{\hat P}_E {\boldsymbol v}_b` are linearly dependent although
   the vectors :math:`{\boldsymbol v}_b` are not;
-  the rank of the Hankel matrix :math:`T_0`, which is the sum of :math:`r` over all the eigenvalues
   that enter the moments (those inside the circle, and those outside with a non-negligible factor
   :math:`1/(1 + \xi^{n_q})`), as far as the cut-off of the singular values and the size :math:`n_l m` allow.

The rank of the residue therefore gives a lower bound of the degeneracy and nothing more.
Moreover the method cannot distinguish a degenerate eigenvalue from several eigenvalues which are closer than
the accuracy of the computed poles: both give several poles at almost the same place, and the sum of the residues
is :math:`U^\dagger {\hat P} V` with the projector onto all of them in either case.
The distance below which poles are summed is a choice of the user, and the result must be read together with it.

The linear equations at all the quadrature points are solved at once
by the shifted Krylov method: the matrix-vector products are those of a single linear solve
(of the slowest shift), and each point adds only operations on scalars and on the projected vectors.

.. _kpmalgorithm:

Kernel polynomial method
------------------------

The kernel polynomial method expands a function of a Hermitian matrix :math:`{\hat H}`
in the Chebyshev polynomials :math:`T_n(x) = \cos(n \arccos x)`.
The matrix is scaled so that its eigenvalues are in :math:`[-1, 1]`,

.. math::

   {\tilde H} = \frac{{\hat H} - b}{a}, \qquad
   a = \frac{(E_{\rm max} - E_{\rm min}) (1 + \epsilon)}{2}, \qquad
   b = \frac{E_{\rm max} + E_{\rm min}}{2},

and the moments

.. math::

   \mu_n = \langle {\boldsymbol l} | T_n({\tilde H}) | {\boldsymbol r} \rangle
   = \langle {\boldsymbol l} | {\boldsymbol v}_n \rangle

are obtained from the three-term recurrence

.. math::

   {\boldsymbol v}_0 = {\boldsymbol r}, \qquad
   {\boldsymbol v}_1 = {\tilde H} {\boldsymbol v}_0, \qquad
   {\boldsymbol v}_{n+1} = 2 {\tilde H} {\boldsymbol v}_n - {\boldsymbol v}_{n-1},

with one matrix-vector product for each moment.
For :math:`{\boldsymbol l} = {\boldsymbol r}`, the relation
:math:`2 T_m T_n = T_{m+n} + T_{|m-n|}` gives two moments for each product:

.. math::

   \mu_{2n} = 2 \langle {\boldsymbol v}_n | {\boldsymbol v}_n \rangle - \mu_0, \qquad
   \mu_{2n+1} = 2 \langle {\boldsymbol v}_n | {\boldsymbol v}_{n+1} \rangle - \mu_1 .

Since :math:`|T_n(x)| \le 1` for :math:`|x| \le 1`,
the norm of :math:`{\boldsymbol v}_n` never exceeds that of :math:`{\boldsymbol r}`.
Outside this interval :math:`T_n` grows exponentially with :math:`n`;
the library stops when the norm of :math:`{\boldsymbol v}_n` exceeds that of :math:`{\boldsymbol r}`.
This catches a divergence, but an eigenvalue outside :math:`[E_{\rm min}, E_{\rm max}]`
with a small weight in :math:`{\boldsymbol r}` can spoil the higher moments before that happens (see :ref:`kpm`).

With :math:`x = (E - b) / a = \cos \theta`, the spectral function is

.. math::

   \langle {\boldsymbol l} | \delta(E - {\hat H}) | {\boldsymbol r} \rangle
   \approx \frac{1}{\pi a \sin \theta}
   \left[ g_0 \mu_0 + 2 \sum_{n=1}^{N-1} g_n \mu_n \cos(n \theta) \right] ,

and the Green's function at a complex energy :math:`z` is

.. math::

   \langle {\boldsymbol l} | (z - {\hat H})^{-1} | {\boldsymbol r} \rangle
   \approx \frac{1}{a s}
   \left[ g_0 \mu_0 + 2 \sum_{n=1}^{N-1} g_n \mu_n w^n \right] ,
   \qquad \zeta = \frac{z - b}{a}, \quad s = \sqrt{\zeta^2 - 1}, \quad w = \zeta - s ,

where the branch of the square root is that with :math:`|w| \le 1`.
Without the factors :math:`g_n` the second formula is exact for :math:`N \to \infty`,
and it converges as :math:`|w|^N` when :math:`z` is away from the interval.
On the interval (:math:`\zeta = x` real, :math:`|x| < 1`) the retarded branch
:math:`s = i \sin \theta`, :math:`w = e^{-i \theta}` is taken; :math:`|w| = 1` there
and the truncated series oscillates (Gibbs oscillation).
The factors :math:`g_n` of a kernel damp the high moments and remove it,
at the price of a finite resolution:

.. math::

   g_n^{\rm Jackson} = \frac{(N - n + 1) \cos(q n) + \sin(q n) \cot q}{N + 1},
   \quad q = \frac{\pi}{N + 1}; \qquad
   g_n^{\rm Lorentz} = \frac{\sinh[\lambda (1 - n / N)]}{\sinh \lambda} .

The Jackson kernel replaces :math:`\delta(E - E_k)` by a non-negative peak
which is nearly a Gaussian of the width :math:`\sigma \approx (\pi a / N) \sin \theta`,
and the Lorentz kernel by nearly a Lorentzian of the half width :math:`\lambda a \sin \theta / N`,
i.e. the Green's function at :math:`z \approx E + i \lambda a \sin \theta / N`.
See A. Weiße, G. Wellein, A. Alvermann and H. Fehske, Rev. Mod. Phys. **78**, 275 (2006).

.. _expmalgorithm:

Krylov-subspace time evolution
------------------------------

For a Hermitian :math:`{\hat H}`, a vector :math:`{\boldsymbol \psi}` and a complex number :math:`c`,
:math:`\exp(c {\hat H}) {\boldsymbol \psi}` is computed without any other operation with :math:`{\hat H}`
than the products :math:`{\hat H} {\boldsymbol v}` (:ref:`expm`).
The interval is divided into sub-steps,
:math:`c = \sum_n c_n` with :math:`c_n = s_n c` and :math:`0 < s_n \le 1`,
whose lengths are chosen by the program.

In one sub-step, starting from :math:`{\boldsymbol v}_1 = {\boldsymbol \psi} / |{\boldsymbol \psi}|`,
the Lanczos process builds an orthonormal basis
:math:`V_j = ({\boldsymbol v}_1, \ldots, {\boldsymbol v}_j)` of the Krylov subspace
:math:`{\rm span}\{{\boldsymbol \psi}, {\hat H}{\boldsymbol \psi}, \ldots, {\hat H}^{j-1}{\boldsymbol \psi}\}`,
with one product per dimension:

.. math::

   {\hat H} V_j = V_j T_j + \beta_j {\boldsymbol v}_{j+1} {\boldsymbol e}_j^T ,
   \qquad T_j = V_j^\dagger {\hat H} V_j =
   \begin{pmatrix} \alpha_1 & \beta_1 & & \\ \beta_1 & \alpha_2 & \ddots & \\ & \ddots & \ddots & \beta_{j-1} \\ & & \beta_{j-1} & \alpha_j \end{pmatrix} .

The approximation is the exponential of the small real symmetric tridiagonal matrix :math:`T_j`,
which is computed from its eigenvalues and eigenvectors (LAPACK ``dstev``):

.. math::

   \exp(c_n {\hat H}) {\boldsymbol \psi} \approx |{\boldsymbol \psi}| V_j {\boldsymbol y}(1),
   \qquad {\boldsymbol y}(\sigma) = \exp(\sigma c_n T_j) {\boldsymbol e}_1 .

In the program each new vector :math:`{\hat H} {\boldsymbol v}_j` is orthogonalized against *all* the previous
basis vectors (modified Gram-Schmidt method; repeated when most of the vector is removed),
so that the basis stays orthonormal to rounding accuracy; this is the reason for the ``mmax`` stored vectors.
The elements of :math:`V_j^\dagger {\hat H} {\boldsymbol v}_j` which vanish for a Hermitian matrix
(those above the tridiagonal and the imaginary part of the diagonal one),
and the difference between the element next to the diagonal and :math:`\beta_{j-1}`, with which it coincides
for a Hermitian matrix, are used as the test of Hermiticity.

**Error estimate.** The error of the approximation above is exactly

.. math::

   \exp(c_n {\hat H}) {\boldsymbol \psi} - |{\boldsymbol \psi}| V_j {\boldsymbol y}(1)
   = |{\boldsymbol \psi}| \, c_n \beta_j \int_0^1 d\sigma \,
   y_j(\sigma) \exp[(1-\sigma) c_n {\hat H}] {\boldsymbol v}_{j+1} ,

where :math:`y_j` is the last element of :math:`{\boldsymbol y}`. The program uses

.. math::

   \varepsilon_j(c_n) = \frac{|c_n| \beta_j}{|{\boldsymbol y}(1)|}
   \int_0^1 d\sigma \, |y_j(\sigma)| \, e^{(1-\sigma) \mu} ,
   \qquad \mu = \max_k {\rm Re} (c_n \theta_k) ,

as the estimate of the error relative to the norm of the result,
where :math:`\theta_k` are the eigenvalues of :math:`T_j` and the columns of :math:`Q` its eigenvectors.

The integrand, :math:`|y_j(\sigma)| e^{-\sigma \mu} = |\sum_k Q_{jk} Q_{1k} e^{\sigma (c_n \theta_k - \mu)}|`,
is the modulus of a sum of :math:`j` exponentials whose exponents differ by at most
:math:`w = |c_n| (\theta_{\rm max} - \theta_{\rm min})`: it oscillates or decays on the scale :math:`1/w`.
The integral is computed by the Simpson rule with :math:`4 (8 + j + \lceil w / 2 \rceil)` intervals,
so that the exponents advance by at most 1/2 per interval,
and the difference from the same rule with every second point is added to the result
as the allowance for the error of the quadrature.
(A fixed number of points could sample an oscillating integrand only near its zeros
and report a vanishing error for a wrong result.)
For :math:`w > w_{\rm max} = \min(2000, 40 + j^2)` the quadrature is replaced by the bound
:math:`|y_j(\sigma)| e^{-\sigma \mu} \le \sum_k |Q_{jk} Q_{1k}| e^{\sigma {\rm Re} (c_n \theta_k - \mu)}`,
which is integrated analytically. It is pessimistic, and its effect is that the program adds dimensions
or shortens the sub-step until :math:`w \le w_{\rm max}` (unless :math:`\beta_j` is so small that the bound suffices).
Nothing is lost by this: a Krylov subspace of dimension :math:`j` is accurate only for
:math:`w` of the order of :math:`j` in real time and of :math:`j^2` in imaginary time.

For a purely imaginary :math:`c` (real-time evolution) the exponential in the integrand of the error is unitary,
:math:`\mu = 0`, and :math:`\varepsilon_j` is an upper bound of the error in exact arithmetic,
apart from the error of the quadrature: that error is not bounded rigorously,
but the integrand is resolved as described above (for :math:`w > w_{\rm max}` there is no quadrature and the bound is rigorous).
For other :math:`c` the norm of that exponential is replaced by its value in the Krylov subspace,
which can be smaller than the true one: :math:`\varepsilon_j` is then an estimate and not a bound
(in tests the actual error was up to 1.4 times the estimate).
Rounding errors are not included in either case.

**Choice of the sub-steps.** Let :math:`\rho` be the part of the interval which remains
(:math:`\rho = 1` at the beginning) and :math:`\epsilon` the tolerance ``tol``.
After each product the estimate for the whole remainder, :math:`\varepsilon_j(\rho c)`, is computed.

-  If :math:`\varepsilon_j(\rho c) \le \epsilon \rho`, the evolution finishes with this dimension.
-  Otherwise the dimension is increased, up to ``mmax``.
-  At :math:`j =` ``mmax`` the largest part :math:`s` with
   :math:`\varepsilon_j(s \rho c) \le \epsilon \rho s` is searched by reducing :math:`s` from 1
   (by the factor :math:`0.9 [\epsilon \rho s / \varepsilon_j]^{1/(j-1)}`, limited to the range from 0.1 to 0.9),
   the vector is advanced by :math:`s \rho c`, and a new Krylov subspace is started from it.
   The same is done with the available dimension when ``itermax`` products have been used,
   if that dimension is at least two: with :math:`j = 1` the estimate and the allowance are both
   proportional to :math:`s`, so that a shorter sub-step does not help,
   and the routine stops at the end of the previous sub-step (``status(2) = 1``; ``est(1)`` is 0 if there is none).

The allowance of a sub-step is proportional to its length, so that the sum of the estimates
(``est(2)``) does not exceed :math:`\epsilon`.
When :math:`\beta_j = 0` (the Krylov subspace is invariant; "lucky breakdown")
the approximation is exact for any length and the evolution finishes.
:math:`\beta_j` is compared with zero only after the repeated orthogonalization has shown that the
remainder is rounding noise; no threshold is used otherwise, and a small :math:`\beta_j`
simply gives a small estimate.

The norm of the vector is carried as its logarithm, separately from the normalized vector:
it is changed by :math:`\log |{\boldsymbol y}(1)|` in each sub-step, and not at all for a purely imaginary :math:`c`,
for which :math:`|{\boldsymbol y}(1)| = 1` exactly.

**Cost.** One product per dimension; in a sub-step of dimension :math:`m`,
about :math:`m^2/2` inner products and vector updates of the length of the vectors
for the orthogonalization, and :math:`O(m^3)` operations for each of the :math:`m`
eigenvalue problems of :math:`T_j` (:math:`O(m^4)` in total, independent of the length of the vectors),
and at most :math:`O(j^3)` operations for each error estimate.
The memory is ``mmax`` + 2 vectors besides :math:`{\boldsymbol \psi}`.
For a given tolerance the number of products of a long real-time evolution is roughly proportional to
:math:`|c| \times` (width of the spectrum of :math:`{\hat H}`), with a factor which decreases with ``mmax``
(see :ref:`tutorialexpm`).

.. _blockalgorithm:

Shifted block BiCG method
-------------------------

For a block :math:`B` of :math:`s` right-hand sides the routines ``komega_bbicg_*``
(:ref:`block`) use the block Lanczos form of the block BiCG method.
The blocks :math:`V_k` and :math:`W_k` (:math:`s` orthonormal columns each) are generated by

.. math::

   {\hat H} V_k &= V_{k-1} B_k + V_k A_k + V_{k+1} C_{k+1},

   {\hat H}^\dagger W_k &= W_{k-1} {\tilde B}_k + W_k {\tilde A}_k + W_{k+1} {\tilde C}_{k+1},

starting from :math:`B = V_1 C_1` and the shadow block :math:`{\tilde B} = W_1 {\tilde C}_1`.
With :math:`\delta_k = W_k^\dagger V_k`, the :math:`s \times s` coefficients

.. math::

   A_k = \delta_k^{-1} W_k^\dagger {\hat H} V_k, \quad
   {\tilde A}_k = \delta_k^{-\dagger} (W_k^\dagger {\hat H} V_k)^\dagger, \quad
   B_k = \delta_{k-1}^{-1} {\tilde C}_k^\dagger \delta_k, \quad
   {\tilde B}_k = \delta_{k-1}^{-\dagger} C_k^\dagger \delta_k^\dagger

make the blocks biorthogonal, :math:`W_i^\dagger V_j = 0` for :math:`i \ne j`, and
:math:`V_{k+1} C_{k+1}` is the QR factorization of
:math:`{\hat H} V_k - V_k A_k - V_{k-1} B_k`
(by the Gram-Schmidt process with reorthogonalization; likewise for :math:`W_{k+1} {\tilde C}_{k+1}`).
In the program this block is made orthogonal to :math:`W_k` and :math:`W_{k-1}` a second time,
the corrections being added to :math:`A_k` and :math:`B_k`
(without this the residual can stop decreasing when :math:`\delta_k` is not well conditioned).
The blocks before :math:`k-1` are not stored.

These blocks do not depend on the shift. For each shift :math:`z` the approximate solution
in the block Krylov subspace of :math:`k` blocks is

.. math::

   X_k(z) = (V_1, \ldots, V_k) (z - T_k)^{-1} E_1 C_1 ,

where :math:`T_k` is the block tridiagonal matrix of :math:`A_j`, :math:`B_j` and :math:`C_j`
and :math:`E_1` consists of the first :math:`s` columns of the unit matrix
(the residual is orthogonal to :math:`W_1, \ldots, W_k`).
Only its projection onto the vectors :math:`{\boldsymbol u}_a`, :math:`x(z) = U^\dagger X(z)`, is computed,
through the block LU factorization of :math:`z - T_k`:

.. math::

   u_k &= z - A_k - C_k u_{k-1}^{-1} B_k \qquad (u_1 = z - A_1),

   d_k &= (U^\dagger V_k + d_{k-1} B_k) u_k^{-1} \qquad (d_0 = 0),

   x_k &= x_{k-1} + d_k g_k \qquad (g_1 = C_1),

   g_{k+1} &= C_{k+1} u_k^{-1} g_k .

The residual is :math:`B - (z - {\hat H}) X_k(z) = V_{k+1} g_{k+1}`,
so that its Frobenius norm is that of the :math:`s \times s` matrix :math:`g_{k+1}`.
This relation follows from the recurrence of :math:`V_k` alone
and does not rely on the biorthogonality.
Each shift needs only operations on :math:`s \times s` and :math:`n_l \times s` matrices;
there is no seed system and no seed switching.
For :math:`s = 1` the iterates are those of the shifted BiCG method.

The Hermitian positive definite case of this formulation is the block Lanczos-based method of
S. Birk and A. Frommer, arXiv:1205.0359;
the block Lanczos process for a non-Hermitian matrix is that used in the block QMR method of
R. W. Freund and M. Malhotra, Linear Algebra Appl. **254**, 119 (1997),
which in addition removes the linearly dependent columns (deflation) and uses look-ahead.
Look-ahead is not done here: the iteration ends with a status code
when :math:`\delta_k` or :math:`u_k` is exactly singular (see :ref:`block`).
Linearly dependent columns end the iteration with a status code when the solver is started with
``komega_bbicg_init``, and are removed as described below when it is started with ``komega_bbicg_init_defl``.

.. _blockdeflation:

Deflation
~~~~~~~~~

All the formulae above hold for blocks of different widths:
:math:`V_k` and :math:`W_k` have :math:`m_k` columns, :math:`C_{k+1}` is :math:`m_{k+1} \times m_k`,
:math:`B_k` is :math:`m_{k-1} \times m_k`, :math:`u_k` is :math:`m_k \times m_k`,
and :math:`g_k` is :math:`m_k \times s` (one column for each right-hand side).
``komega_bbicg_init_defl`` uses this for the right-hand sides and during the iteration.

**Right-hand sides.**
The columns of :math:`B` are taken in their order (no pivoting).
The column :math:`{\boldsymbol b}_j` is orthogonalized against the columns of :math:`V_1` kept so far;
if the norm of what is left, :math:`{\boldsymbol e}_j`, is larger than
:math:`\tau \|{\boldsymbol b}_j\|`, it is normalized and added to :math:`V_1`, otherwise it is dropped:

.. math::

   B = V_1 C_1 + E, \qquad \|{\boldsymbol e}_j\| \le \tau \|{\boldsymbol b}_j\| ,

with :math:`V_1` of :math:`m_1 \le s` columns, :math:`C_1` of size :math:`m_1 \times s`,
and :math:`\tau = \max({\tt deftol}, 100\, s\, \varepsilon)`.
The test is relative to the norm of each column, so that the scale of a column does not matter;
a zero column is dropped with :math:`{\boldsymbol e}_j = 0`.
The solver then solves :math:`(z - {\hat H}) X = V_1 C_1`.
Because :math:`g_1 = C_1` has one column for each original right-hand side,
:math:`x` is the result for the original columns in their order, and no step of restoration is needed:
a dependent column gets the corresponding combination of the solutions, a zero column gets zero.
What is lost is :math:`(z - {\hat H})^{-1} E`.
The true residual of the column :math:`j` is :math:`V_{k+1} g_{k+1}(:,j) + {\boldsymbol e}_j`,
and the solver reports the upper bound :math:`\|g_{k+1}(:,j)\| + \|{\boldsymbol e}_j\|` of its norm;
the residual norm of the block, which is compared with the threshold, is the root of the sum of the squares of these bounds,
relative to the Frobenius norm of the original :math:`B`.
The norms :math:`\|{\boldsymbol e}_j\|` are known exactly at the start, so that this bound costs nothing.
With :math:`{\tt deftol}` not larger than the threshold the dropped part cannot prevent the convergence;
with a larger one it can, which is reported (status ``6``) as soon as the rest of the residual is below the threshold.
The shadow block is compressed in the same way; if its rank differs from :math:`m_1`
(or at a near breakdown, see below), it is replaced by :math:`V_1`.

**Columns left out during the iteration.**
The recurrence of :math:`V_k`, and with it the residual :math:`V_{k+1} g_{k+1}`, is exact for any choice of the left blocks;
only :math:`A_k` and :math:`B_k` depend on :math:`W`.
The columns of :math:`N_k = {\hat H} V_k - V_k A_k - V_{k-1} B_k` are orthogonalized in their order,
:math:`N_k = V_{k+1} C_{k+1} + E_k`, where the column :math:`{\boldsymbol e}_i` of :math:`E_k` is what is left of a column
which is not added to :math:`V_{k+1}` (zero for the others); :math:`C_{k+1}` is then rectangular.
With :math:`y_k(z) = u_k(z)^{-1} g_k(z)` the residual of the right-hand side :math:`j` becomes
:math:`V_{k+1} g_{k+1}(:,j) + E_k\, y_k(:,j)`.
A column :math:`i` is left out in two cases:

(a) at the level of the rounding errors: :math:`\|{\boldsymbol e}_i\|` is not larger than :math:`100\, s\, \varepsilon` times
    the largest of the norm of the column before the orthogonalization within the block and of the norms of its three terms
    (the column of :math:`{\hat H} V_k`, and the columns :math:`i` of :math:`A_k` and :math:`B_k`);
(b) small and without effect on the result: :math:`\|{\boldsymbol e}_i\| \le \sqrt{\varepsilon}\, h`, where :math:`h` is the largest norm
    of a column of :math:`{\hat H} V` and :math:`{\hat H}^\dagger W` of all the iterations so far (a lower bound of the norm of :math:`{\hat H}`),
    and :math:`\|{\boldsymbol e}_i\|\, \eta_i \le 0.1\, {\tt threshold}\, \|B\|_F / s`, where :math:`\eta_i` is the norm of the row
    :math:`(\max_z |y_k(i,j)|)_{j=1,\dots,s}` (the largest value over the shifts is taken for each element).

There is no user tolerance here.
The case (b) is needed because in floating-point arithmetic a direction in which the Krylov subspace has ended
does not always come out at the rounding level of its own terms: for a non-normal :math:`{\hat H}` the errors of the earlier blocks are amplified.
Such a column, if it is kept, is a basis vector made of rounding errors;
in a scan of random non-normal matrices this gave solutions with errors far above the threshold which were reported as converged
(also with the solver without deflation, when it did not stop with the status ``6``).
The second condition of (b) lets a column go only if its part in the residual block at every shift, relative to :math:`\|B\|_F`,
is at most a tenth of the share of one column in the threshold (the width never grows, so that not more than :math:`s` columns are left out in all);
the first one keeps a direction which is still a genuine part of the Krylov subspace in the basis.

What is left out is not forgotten.
In the later iterations :math:`{\boldsymbol e}_i` enters the residual of the right-hand side :math:`j` with a coefficient
:math:`c_i(j,z)`, which starts as :math:`y_k(i,j)` and changes because the directions of the solution of the later iterations,
:math:`P_K = (V_K + P_{K-1} B_K) u_K^{-1}`, contain the earlier ones:

.. math::

   B - (z - {\hat H}) X_K = V_{K+1} g_{K+1} + E + \sum_i {\boldsymbol e}_i\, c_i(:,z), \qquad
   \gamma_i \leftarrow \gamma_i\, u_{K-1}^{-1} B_K, \quad c_i \leftarrow c_i + \gamma_i\, y_K \quad (K > k),

where the row vector :math:`\gamma_i` is the unit vector :math:`i` and :math:`c_i = y_k(i,:)` in the iteration :math:`k`
in which the column is left out, and :math:`E` is what was dropped from the right-hand sides.
The solver follows these small quantities (one row of length :math:`m_K` for each column left out and each shift)
and reports the upper bound

.. math::

   \|g_{K+1}(:,j)\| + \|{\boldsymbol e}^{(1)}_j\| + \sum_i \|{\boldsymbol e}_i\|\, |c_i(j,z)|

as the residual norm of the right-hand side :math:`j` (:math:`{\boldsymbol e}^{(1)}_j`: what was dropped from the right-hand side itself).
If what was left out alone is above the threshold when the rest has converged, the status ``6`` is returned; it is never reported as converged.

**The left block.**
The new left block is treated in the same way with the rule (a).
In an iteration in which the right block has lost columns, the size condition of (b),
:math:`\|{\boldsymbol e}_i\| \le \sqrt{\varepsilon}\, h`, is used for it as well
(nothing of the right recurrence or of the residuals depends on what is left out of the left block).
If both new blocks have the same width, :math:`\delta_{k+1}` is square again
and the iteration goes on as the block Lanczos process with narrower blocks.
This is the usual case for a Hermitian :math:`{\hat H}` with the shadow block :math:`B`.

**Restart.**
For a non-Hermitian :math:`{\hat H}` the right block can lose a column while the left block does not
(a combination of the right-hand sides has reached a right-invariant subspace), or the reverse.
Then :math:`\delta_{k+1}` would be rectangular. Leaving out columns of the other block as well
destroys the recurrence of that block, and with it the biorthogonality to the earlier blocks which the short recurrence relies on
(in a numerical experiment the residual grew without bound).
The solver starts the process again instead: the residuals at all the shifts are
:math:`V_{k+1} g_{k+1}(z)` with the same block :math:`V_{k+1}`, so that the problem which is left is again
a shifted block system with the right-hand sides :math:`V_{k+1}` and the coefficients :math:`g_{k+1}(z)` in place of :math:`C_1`.
The solver sets :math:`W_{k+1} = V_{k+1}`, forgets the earlier blocks (:math:`B_{k+1} = 0`, :math:`d_k = 0`),
and goes on; :math:`x` and :math:`g` are kept (and the coefficients :math:`c_i` no longer change, since :math:`B_{k+1} = 0`).
This is exact, but the Krylov subspace built so far is given up,
so that the convergence is that of a restarted method from that point.

The same is done at a near breakdown: when the two new blocks have the same width but
the Frobenius norm of :math:`(W_{k+1}^\dagger V_{k+1})^{-1}` is above :math:`10^5`
(both blocks have orthonormal columns, so that this norm is at least :math:`\sqrt{m}`, and it is large
when a direction of one block is nearly orthogonal to the other block).
The coefficients of the later iterations and their rounding errors grow with this norm;
there is no look-ahead, and a restart is the remedy which keeps the residuals exact.
The shadow block given by the program is tested in the same way at the start and replaced by :math:`V_1` if the norm is above the limit.
This test costs one more product of two blocks (:math:`m^2` inner products, one reduction in an MPI program) in each iteration.
The value :math:`10^5` is empirical: in the scans described in the remarks at the end of :ref:`block` a limit of :math:`10^2` restarted so often
that many solves ended with ``itermax``, and :math:`10^6` let a residual above the threshold through.

When no column is left, the Krylov subspace is invariant and the residual is what was left out:
the iteration ends as converged or, if that alone is above the threshold, with the status ``6``.

All the decisions are taken from quantities which are reduced over the processes of an MPI program
(norms and Gram matrices), so that they are the same on all of them.
As long as no column has been left out, there was no restart and the shadow block was not replaced at the start,
the arithmetic of :math:`x` and of the residual norms is that of the solver without deflation, to the bit.
