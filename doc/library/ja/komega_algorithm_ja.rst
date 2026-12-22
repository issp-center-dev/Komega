アルゴリズム
============

行列の対称性およびシフトの型に応じて次の4種類の手法を選択する.

-  一般の複素行列 :math:`H` と複素シフト: Shifted BiCG :ref:`[1] <ref>`.
-  複素対称行列 :math:`H^T=H` (実対称行列を含む) と複素シフト: Shifted COCG.
-  エルミート行列と実シフト: Shifted CG (複素ベクトル).
-  実対称行列と実シフト: Shifted CG (実ベクトル).

BiCGではリバース・コミュニケーションにより利用者が :math:`Hv` と
:math:`H^\dagger v` の両方を計算する. 同一の行列ベクトル積を利用できる
のは :math:`H=H^\dagger` の場合に限る. 一般の非エルミート行列で収束が
保証されるわけではなく, breakdown が起こり得る. CGの通常の収束保証には
シフト後の係数行列の定値性 (全体の符号反転を含む) が必要である.
付属のサンプルプログラム ShiftK.out は引き続きエルミート行列を対象とする.

いずれの場合も Seed switching :ref:`[2] <ref>` を行う. 左ベクトルが :math:`N_L` 個,
右ベクトルが :math:`N_R` 個(典型的には1個)あるとする. 以下,
各手法のアルゴリズムを記載する.

Seed switch 付き Shifted BiCG法
-------------------------------

:math:`G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)`

do :math:`j = 1 \cdots N_R`

   :math:`{\boldsymbol r} = {\boldsymbol \varphi_j}`,

   :math:`{\tilde {\boldsymbol r}} =` 任意,
   :math:`{\boldsymbol r}^{\rm old} = {\tilde {\boldsymbol r}}^{\rm old} = {\bf 0}`

   :math:`p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)`

   :math:`\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0`

   do iteration

      :math:`\circ` シード方程式

      :math:`\rho^{\rm old} = \rho,\; \rho = {\tilde {\boldsymbol r}}^* \cdot {\boldsymbol r}`

      :math:`\beta = \rho / \rho^{\rm old}`

      :math:`{\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}`

      :math:`\alpha^{\rm old} = \alpha,\; \alpha = \frac{\rho}{{\tilde {\boldsymbol r}}^*\cdot{\boldsymbol q} - \beta \rho / \alpha }`

      :math:`\circ` シフト方程式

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

      :math:`|\pi_k|` が最も小さい :math:`k` を探す. :math:`\rightarrow z_{\rm seed},\; \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}`

      :math:`{\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old},\; {\tilde {\boldsymbol r}} = {\tilde {\boldsymbol r}} / \pi_{\rm seed}^*,\; {\tilde {\boldsymbol r}}^{\rm old} = {\tilde {\boldsymbol r}}^{\rm old} / \pi_{\rm seed}^{{\rm old}*}`

      :math:`\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha`, :math:`\rho = \rho / (\pi_{\rm seed}^{\rm old} \pi_{\rm seed}^{\rm old})`

      :math:`\{\pi_k = \pi_k / \pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}`

      if( :math:`|{\boldsymbol r}| <` Threshold) exit

   end do iteration

end do :math:`j`

Seed switch 付き Shifted COCG法
-------------------------------

BiCGのアルゴリズムで,
:math:`{\tilde {\boldsymbol r}} = {\boldsymbol r}^*,\; {\tilde {\boldsymbol r}}^{\rm old} = {\boldsymbol r}^{{\rm old}*}` とすると得られる.

:math:`G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)`

do :math:`j = 1 \cdots N_R`

   :math:`{\boldsymbol r} = {\boldsymbol \varphi_j}`, :math:`{\boldsymbol r}^{\rm old} = {\bf 0}`

   :math:`p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)`

   :math:`\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0`

   do iteration

      :math:`\circ` シード方程式

      :math:`\rho^{\rm old} = \rho,\; \rho = {\boldsymbol r} \cdot {\boldsymbol r}`

      :math:`\beta = \rho / \rho^{\rm old}`

      :math:`{\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}`

      :math:`\alpha^{\rm old} = \alpha,\; \alpha = \frac{\rho}{{\boldsymbol r}\cdot{\boldsymbol q} - \beta \rho / \alpha }`

      :math:`\circ` シフト方程式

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

      :math:`|\pi_k|` が最も小さい :math:`k` を探す. :math:`\rightarrow z_{\rm seed},\; \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}`
                  
      :math:`{\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old}`

      :math:`\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha`, :math:`\rho = \rho / (\pi_{\rm seed}^{\rm old} \pi_{\rm seed}^{\rm old})`

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}`

      if( :math:`|{\boldsymbol r}| <` Threshold) exit

   end do iteration

end do :math:`j`

Seed switch 付き Shifted CG法
-----------------------------

BiCGのアルゴリズムで,
:math:`{\tilde {\boldsymbol r}} = {\boldsymbol r},\; {\tilde {\boldsymbol r}}^{\rm old} = {\boldsymbol r}^{\rm old}` とすると得られる.

:math:`G_{i j}(z_k) = 0 (i=1 \cdots N_L,\; j = 1 \cdots N_R,\; k=1 \cdots N_z)`

do :math:`j = 1 \cdots N_R`

   :math:`{\boldsymbol r} = {\boldsymbol \varphi_j}`, :math:`{\boldsymbol r}^{\rm old} = {\bf 0}`

   :math:`p_{i k} = 0(i=1 \cdots N_L,\; k=1 \cdots N_z),\; \pi_k=\pi_k^{\rm old} = 1(k=1 \cdots N_z)`

   :math:`\rho = \infty,\; \alpha = 1,\; z_{\rm seed}=0`

   do iteration

      :math:`\circ` シード方程式

      :math:`\rho^{\rm old} = \rho,\; \rho = {\boldsymbol r}^* \cdot {\boldsymbol r}`

      :math:`\beta = \rho / \rho^{\rm old}`

      :math:`{\boldsymbol q} = (z_{\rm seed} {\hat I} - {\hat H}){\boldsymbol r}`

      :math:`\alpha^{\rm old} = \alpha,\; \alpha = \frac{\rho}{{\boldsymbol r}^* \cdot {\boldsymbol q} - \beta \rho / \alpha }`

      :math:`\circ` シフト方程式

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

      :math:`|\pi_k|` が最も小さい :math:`k` を探す. :math:`\rightarrow z_{\rm seed},\; \pi_{\rm seed},\; \pi_{\rm seed}^{\rm old}`

      :math:`{\boldsymbol r} = {\boldsymbol r} / \pi_{\rm seed},\; {\boldsymbol r}^{\rm old} = {\boldsymbol r}^{\rm old} / \pi_{\rm seed}^{\rm old}`

      :math:`\alpha = (\pi_{\rm seed}^{\rm old} / \pi_{\rm seed}) \alpha`, :math:`\rho = \rho / {\pi_{\rm seed}^{\rm old}}^2`

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old}/\pi_{\rm seed}^{\rm old}\}`

      if( :math:`|{\boldsymbol r}| <` Threshold) exit

   end do iteration

end do :math:`j`


.. _ssalgorithm:

櫻井・杉浦法
------------

シフト線形方程式ソルバーで得られる射影されたレゾルベント

.. math::

   G_{ab}(z) = {\boldsymbol u}_a^\dagger (z - {\hat H})^{-1} {\boldsymbol v}_b
   = \sum_i \frac{R^{(i)}_{ab}}{z - \lambda_i}

は :math:`{\hat H}` の固有値 :math:`\lambda_i` に極を持つ
(:math:`{\hat H}` がエルミートの場合,
:math:`R^{(i)}_{ab} = \langle {\boldsymbol u}_a | \phi_i \rangle \langle \phi_i | {\boldsymbol v}_b \rangle`).
櫻井・杉浦法では, 円(中心 :math:`\gamma`, 半径 :math:`\rho`)の内部にある極を,
円周上での :math:`G` のモーメントから取り出す.
:math:`n_q` 個の求積点を :math:`z_j = \gamma + \rho \zeta_j`,
:math:`\zeta_j = \exp[2 \pi i (j - 1/2) / n_q]` とすると, モーメントは

.. math::

   M_k = \frac{1}{n_q} \sum_{j=1}^{n_q} \zeta_j^{k+1} G(z_j)
   = \sum_i \frac{R^{(i)}}{\rho (1 + \xi_i^{n_q})} \xi_i^k
   \qquad (k = 0, \ldots, 2 m - 1)

となる. ここで :math:`\xi_i = (\lambda_i - \gamma) / \rho` である.
因子 :math:`1/(1 + \xi_i^{n_q})` は数値積分に由来し,
円の内部ではほぼ1, 外部では減衰する.
:math:`\xi_i` は(ブロック)Hankel行列

.. math::

   T_0 = (M_{i+j-2})_{i,j=1}^m, \qquad T_1 = (M_{i+j-1})_{i,j=1}^m,
   \qquad T_1 {\boldsymbol y} = \xi T_0 {\boldsymbol y}

の一般化固有値である.
プログラムでは, まず :math:`g` の各行・各列に2の冪を掛けて, 0でない要素の大きさが1程度になるようにする
(A. R. Curtis, J. K. Reidの最小二乗スケーリング, J. Inst. Math. Appl. **10**, 118 (1972). :math:`{\boldsymbol u}_a`, :math:`{\boldsymbol v}_b` の長さを変えることに相当し, 重みを求める際に元に戻す).
これにより, 以下の打ち切りはこれらの長さによらない.
:math:`T_0` を特異値分解 :math:`T_0 \approx U \Sigma W^\dagger` で打ち切り,
:math:`\Sigma^{-1/2} U^\dagger T_1 W \Sigma^{-1/2}` の固有値 :math:`\xi_i` と
右固有ベクトル :math:`Q` を求める.
:math:`|\xi_i| < 1` のものから :math:`\lambda_i = \gamma + \rho \xi_i` が得られ,

.. math::

   R^{(i)} = \rho (1 + \xi_i^{n_q})
   \left[ U \Sigma^{1/2} Q \right]_{1:n_l, i} \left[ Q^{-1} \Sigma^{1/2} W^\dagger \right]_{i, 1:n_l}

となる.
すべての求積点での線形方程式はシフトクリロフ部分空間法で同時に解かれるので,
行列ベクトル積の回数は(最も収束の遅いシフト点についての)線形方程式1本分であり,
求積点ごとに加わるのはスカラーと射影ベクトルの演算だけである.

.. _blockalgorithm:

Shifted block BiCG法
--------------------

:math:`s` 本の右辺ベクトルからなるブロック :math:`B` に対して,
``komega_bbicg_*`` ( :ref:`block` )はブロックBiCG法のブロックLanczos形式を用いる.
ブロック :math:`V_k`, :math:`W_k` (それぞれ :math:`s` 本の正規直交な列からなる)を,
:math:`B = V_1 C_1` と影のブロック :math:`{\tilde B} = W_1 {\tilde C}_1` から出発して

.. math::

   {\hat H} V_k &= V_{k-1} B_k + V_k A_k + V_{k+1} C_{k+1},

   {\hat H}^\dagger W_k &= W_{k-1} {\tilde B}_k + W_k {\tilde A}_k + W_{k+1} {\tilde C}_{k+1}

により生成する.
:math:`\delta_k = W_k^\dagger V_k` として, :math:`s \times s` の係数を

.. math::

   A_k = \delta_k^{-1} W_k^\dagger {\hat H} V_k, \quad
   {\tilde A}_k = \delta_k^{-\dagger} (W_k^\dagger {\hat H} V_k)^\dagger, \quad
   B_k = \delta_{k-1}^{-1} {\tilde C}_k^\dagger \delta_k, \quad
   {\tilde B}_k = \delta_{k-1}^{-\dagger} C_k^\dagger \delta_k^\dagger

ととると, ブロックは双直交になる(:math:`i \ne j` に対して :math:`W_i^\dagger V_j = 0`).
:math:`V_{k+1} C_{k+1}` は
:math:`{\hat H} V_k - V_k A_k - V_{k-1} B_k` のQR分解である
(再直交化付きのGram-Schmidt法による. :math:`W_{k+1} {\tilde C}_{k+1}` も同様).
プログラムでは, このブロックを :math:`W_k` と :math:`W_{k-1}` に対してもう一度直交化し,
その補正を :math:`A_k` と :math:`B_k` に加えている
(これを行わないと, :math:`\delta_k` の条件が良くないときに残差が減少しなくなることがある).
:math:`k-1` より前のブロックは保存しない.

これらのブロックはシフトに依存しない. 各シフト :math:`z` について,
:math:`k` 個のブロックからなるブロックKrylov部分空間内の近似解は

.. math::

   X_k(z) = (V_1, \ldots, V_k) (z - T_k)^{-1} E_1 C_1

である. ここで :math:`T_k` は :math:`A_j`, :math:`B_j`, :math:`C_j` からなるブロック3重対角行列,
:math:`E_1` は単位行列の最初の :math:`s` 列である
(残差は :math:`W_1, \ldots, W_k` に直交する).
計算するのはベクトル :math:`{\boldsymbol u}_a` への射影 :math:`x(z) = U^\dagger X(z)` だけであり,
:math:`z - T_k` のブロックLU分解を通して次のように求める.

.. math::

   u_k &= z - A_k - C_k u_{k-1}^{-1} B_k \qquad (u_1 = z - A_1),

   d_k &= (U^\dagger V_k + d_{k-1} B_k) u_k^{-1} \qquad (d_0 = 0),

   x_k &= x_{k-1} + d_k g_k \qquad (g_1 = C_1),

   g_{k+1} &= C_{k+1} u_k^{-1} g_k .

残差は :math:`B - (z - {\hat H}) X_k(z) = V_{k+1} g_{k+1}` であり,
そのフロベニウスノルムは :math:`s \times s` 行列 :math:`g_{k+1}` のそれに等しい.
この関係は :math:`V_k` の漸化式だけから導かれ, 双直交性には依らない.
各シフトで必要なのは :math:`s \times s` および :math:`n_l \times s` の行列の演算だけであり,
シード方程式もシードスイッチもない.
:math:`s = 1` のとき, 反復解はShifted BiCG法のものと一致する.

この定式化のエルミート正定値の場合が,
S. Birk and A. Frommer, arXiv:1205.0359 のブロックLanczos法に基づく方法である.
非エルミート行列に対するブロックLanczos過程は,
R. W. Freund and M. Malhotra, Linear Algebra Appl. **254**, 119 (1997) のブロックQMR法で使われているものであるが,
そこではさらに線形従属な列の除去(デフレーション)とlook-aheadが行われる.
本ライブラリではどちらも行わない. 収束前にブロックが線形従属になった場合,
および :math:`\delta_k` または :math:`u_k` が厳密に特異な場合には, ステータスコードを返して反復を終了する
( :ref:`block` 参照).
