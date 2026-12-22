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
