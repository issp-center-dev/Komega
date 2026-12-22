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

      :math:`\{\pi_k = \pi_k / \pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}`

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

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}`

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

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old}/\pi_{\rm seed}^{\rm old}\}`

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

The linear equations at all the quadrature points are solved at once
by the shifted Krylov method: the matrix-vector products are those of a single linear solve
(of the slowest shift), and each point adds only operations on scalars and on the projected vectors.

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
Neither is done here: the iteration ends with a status code when a block becomes linearly dependent
before convergence, and when :math:`\delta_k` or :math:`u_k` is exactly singular (see :ref:`block`).
