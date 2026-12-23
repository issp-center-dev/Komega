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

.. _kpmalgorithm:

カーネル多項式法
----------------

カーネル多項式法では, エルミート行列 :math:`{\hat H}` の関数を
チェビシェフ多項式 :math:`T_n(x) = \cos(n \arccos x)` で展開する.
固有値が :math:`[-1, 1]` に入るように行列をスケールし,

.. math::

   {\tilde H} = \frac{{\hat H} - b}{a}, \qquad
   a = \frac{(E_{\rm max} - E_{\rm min}) (1 + \epsilon)}{2}, \qquad
   b = \frac{E_{\rm max} + E_{\rm min}}{2},

モーメント

.. math::

   \mu_n = \langle {\boldsymbol l} | T_n({\tilde H}) | {\boldsymbol r} \rangle
   = \langle {\boldsymbol l} | {\boldsymbol v}_n \rangle

を三項漸化式

.. math::

   {\boldsymbol v}_0 = {\boldsymbol r}, \qquad
   {\boldsymbol v}_1 = {\tilde H} {\boldsymbol v}_0, \qquad
   {\boldsymbol v}_{n+1} = 2 {\tilde H} {\boldsymbol v}_n - {\boldsymbol v}_{n-1}

から求める. モーメント1つにつき行列ベクトル積が1回必要である.
:math:`{\boldsymbol l} = {\boldsymbol r}` の場合は,
関係式 :math:`2 T_m T_n = T_{m+n} + T_{|m-n|}` により, 1回の積からモーメントが2つ得られる.

.. math::

   \mu_{2n} = 2 \langle {\boldsymbol v}_n | {\boldsymbol v}_n \rangle - \mu_0, \qquad
   \mu_{2n+1} = 2 \langle {\boldsymbol v}_n | {\boldsymbol v}_{n+1} \rangle - \mu_1 .

:math:`|x| \le 1` では :math:`|T_n(x)| \le 1` なので,
:math:`{\boldsymbol v}_n` のノルムが :math:`{\boldsymbol r}` のノルムを超えることはない.
この区間の外では :math:`T_n` は :math:`n` とともに指数関数的に増大する.
本ライブラリは, :math:`{\boldsymbol v}_n` のノルムが :math:`{\boldsymbol r}` のノルムを超えた時点で停止する.
これにより発散は検出されるが, :math:`[E_{\rm min}, E_{\rm max}]` の外にある固有値は,
:math:`{\boldsymbol r}` での重みが小さければ, それ以前に高次のモーメントを狂わせることがある( :ref:`kpm` 参照).

:math:`x = (E - b) / a = \cos \theta` として, スペクトル関数は

.. math::

   \langle {\boldsymbol l} | \delta(E - {\hat H}) | {\boldsymbol r} \rangle
   \approx \frac{1}{\pi a \sin \theta}
   \left[ g_0 \mu_0 + 2 \sum_{n=1}^{N-1} g_n \mu_n \cos(n \theta) \right] ,

複素エネルギー :math:`z` でのグリーン関数は

.. math::

   \langle {\boldsymbol l} | (z - {\hat H})^{-1} | {\boldsymbol r} \rangle
   \approx \frac{1}{a s}
   \left[ g_0 \mu_0 + 2 \sum_{n=1}^{N-1} g_n \mu_n w^n \right] ,
   \qquad \zeta = \frac{z - b}{a}, \quad s = \sqrt{\zeta^2 - 1}, \quad w = \zeta - s

となる. 平方根の分枝は :math:`|w| \le 1` となるものをとる.
因子 :math:`g_n` がなければ2番目の式は :math:`N \to \infty` で厳密であり,
:math:`z` が区間から離れていれば :math:`|w|^N` で収束する.
区間上(:math:`\zeta = x` が実数で :math:`|x| < 1`)では遅延グリーン関数の分枝
:math:`s = i \sin \theta`, :math:`w = e^{-i \theta}` をとる. そこでは :math:`|w| = 1` であり,
打ち切られた級数は振動する(Gibbs振動).
カーネルの因子 :math:`g_n` は高次のモーメントを減衰させてこの振動を取り除くが,
その代わりに分解能が有限になる.

.. math::

   g_n^{\rm Jackson} = \frac{(N - n + 1) \cos(q n) + \sin(q n) \cot q}{N + 1},
   \quad q = \frac{\pi}{N + 1}; \qquad
   g_n^{\rm Lorentz} = \frac{\sinh[\lambda (1 - n / N)]}{\sinh \lambda} .

Jacksonカーネルは :math:`\delta(E - E_k)` を, 幅 :math:`\sigma \approx (\pi a / N) \sin \theta`
のガウス関数に近い非負のピークに置き換える.
Lorentzカーネルは半値半幅 :math:`\lambda a \sin \theta / N` のローレンツ関数に近いピークに置き換える.
これは :math:`z \approx E + i \lambda a \sin \theta / N` でのグリーン関数に相当する.
A. Weiße, G. Wellein, A. Alvermann, H. Fehske, Rev. Mod. Phys. **78**, 275 (2006) を参照.
