.. _algorithm:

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

      :math:`\{\pi_k = \pi_k / \pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}` (収束していない :math:`k` のみ)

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

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old} / \pi_{\rm seed}^{\rm old}\}` (収束していない :math:`k` のみ)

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

      :math:`\{\pi_k = \pi_k/\pi_{\rm seed},\; \pi_k^{\rm old} = \pi_k^{\rm old}/\pi_{\rm seed}^{\rm old}\}` (収束していない :math:`k` のみ)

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

固有値の精度はこれらの行列の条件数に左右される.
:math:`n_l = 1` で重みを持つ固有値が :math:`n` 個の場合, 上の :math:`M_k` の表式から

.. math::

   T_0 = V D V^T, \qquad T_1 = V D \Xi V^T, \qquad
   V_{ki} = \xi_i^{k-1} \quad (k = 1, \ldots, m; \; i = 1, \ldots, n),

   D = {\rm diag} \left[ \frac{R^{(i)}}{\rho (1 + \xi_i^{n_q})} \right], \qquad
   \Xi = {\rm diag} (\xi_i)

となる. :math:`V` は :math:`\xi_i` の :math:`m \times n` Vandermonde行列である
(:math:`V^T` は転置であり, 複素共役はとらない).
:math:`n_l > 1` で固有値が縮退していない場合は
:math:`R^{(i)} = {\boldsymbol a}^{(i)} {\boldsymbol b}^{(i)\dagger}`
(エルミートな :math:`{\hat H}` では
:math:`a^{(i)}_a = \langle {\boldsymbol u}_a | \phi_i \rangle`,
:math:`b^{(i)}_b = \langle {\boldsymbol v}_b | \phi_i \rangle`)
であり, :math:`V` の列はこれらのベクトルとのKronecker積に置き換わる:

.. math::

   T_0 = \sum_{i=1}^{n} \frac{1}{\rho (1 + \xi_i^{n_q})}
   \left( {\boldsymbol w}_i \otimes {\boldsymbol a}^{(i)} \right)
   \left( {\boldsymbol w}_i \otimes {\boldsymbol b}^{(i)*} \right)^T ,
   \qquad {\boldsymbol w}_i = (1, \xi_i, \ldots, \xi_i^{m-1})^T

(:math:`T_1` では和の中に因子 :math:`\xi_i` が加わる).
エルミート行列で円の中心が実数のとき, 節点 :math:`\xi_i` は実数である.
節点が実数で, すべて正であるか原点について対称に並んでいる正方のVandermonde行列
の条件数は, 節点の数とともに少なくとも指数関数的に増大する
[W. Gautschi and G. Inglese, Numer. Math. **52**, 241 (1988)].
この結果はここで現れるすべての場合を含むものではない
(:math:`V` は長方行列であり, 節点は対称でなくても両方の符号をとりうる).
証明としてではなく, 次の予想の根拠として挙げる:
丸められたモーメントから計算される :math:`\xi_i` の誤差は
円内の固有値の数とともに急速に大きくなる.
:math:`D` の重みが小さい場合や, 節点どうしが近い場合にはさらに大きくなると予想される.
チャンネルが :math:`n_l` 個あれば, 同じ数の固有値を :math:`1/n_l` の数の冪で表すことができる.
ただし, 異なる固有値のベクトル :math:`{\boldsymbol a}^{(i)}`, :math:`{\boldsymbol b}^{(i)}`
が十分に独立である場合に限る.
同じベクトルや比例するベクトル :math:`{\boldsymbol u}_a` をチャンネルとして加えても何も得られない.
あるモデルについて測定した誤差を :ref:`ss` の注意に示す. それらはこの描像と合っているが,
測定値であって上界ではない.
そこでは, :math:`n_q` や :math:`m` を増やしても, 特異値の打ち切りを変えても精度は回復しなかった.
これは, 精度の低下が求積ではなくモーメント :math:`M_k` 自体から来ている場合に予想される通りである.

エルミートな :math:`{\hat H}` の縮退した固有値 :math:`E` (固有ベクトル
:math:`\phi_1, \ldots, \phi_d`)は, 次の留数を持つ1つの極として寄与する.

.. math::

   R_E = U^\dagger {\hat P}_E V, \qquad {\hat P}_E = \sum_{k=1}^{d} | \phi_k \rangle \langle \phi_k |,
   \qquad U = ({\boldsymbol u}_1, \ldots, {\boldsymbol u}_{n_l}), \quad
   V = ({\boldsymbol v}_1, \ldots, {\boldsymbol v}_{n_l}) .

ブロックHankel行列の束は, これを(数値的にほぼ)同じ位置にある :math:`r = {\rm rank}\, R_E` 個の固有値で表す.
それぞれの留数はランク1の行列であり, 丸め誤差によって固有空間内で選ばれる基底に依存するので,
定まるのはそれらの和 :math:`R_E` だけである.
``komega_ss_diagnose`` (:ref:`ssdiagnose`)は, 計算された極のうち与えられた距離より近いものをまとめて留数の和をとり,
その和の特異値を計算する.
次の3つの数を区別しなければならない.

-  縮退度 :math:`d`. これは :math:`{\hat H}` の性質である.
-  留数のランク :math:`r = {\rm rank}(U^\dagger {\hat P}_E V) \le \min(d, n_l)`.
   固有空間の状態のうち, 両側から見えるものの数である.
   :math:`n_l < d` の場合, ベクトルと直交する状態がある場合,
   およびベクトル :math:`{\boldsymbol v}_b` は線形独立でも射影 :math:`{\hat P}_E {\boldsymbol v}_b`
   が線形従属である場合には :math:`r < d` となる.
-  Hankel行列 :math:`T_0` のランク. これはモーメントに寄与するすべての固有値
   (円の内側の固有値, および因子 :math:`1/(1 + \xi^{n_q})` が無視できない円の外側の固有値)
   についての :math:`r` の和である(特異値の打ち切りと大きさ :math:`n_l m` が許す範囲で).

したがって, 留数のランクから分かるのは縮退度の下界だけである.
さらに, この方法では, 縮退した固有値と, 計算された極の精度より近くにある複数の固有値とを区別できない.
どちらの場合もほぼ同じ位置に複数の極が現れ, 留数の和は
それらすべてへの射影を用いた :math:`U^\dagger {\hat P} V` になる.
極の和をとる距離は利用者が選ぶものであり, 結果はその値とあわせて読まなければならない.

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

.. _expmalgorithm:

クリロフ部分空間法による時間発展
--------------------------------

エルミート行列 :math:`{\hat H}`, ベクトル :math:`{\boldsymbol \psi}`, 複素数 :math:`c` に対して,
:math:`\exp(c {\hat H}) {\boldsymbol \psi}` を, :math:`{\hat H}` については行列ベクトル積
:math:`{\hat H} {\boldsymbol v}` のみを用いて計算する( :ref:`expm` ).
区間はサブステップに分割される. すなわち
:math:`c = \sum_n c_n`, :math:`c_n = s_n c`, :math:`0 < s_n \le 1` とし,
その長さはプログラムが決める.

1つのサブステップでは, :math:`{\boldsymbol v}_1 = {\boldsymbol \psi} / |{\boldsymbol \psi}|` から始めて,
ランチョス過程によりクリロフ部分空間
:math:`{\rm span}\{{\boldsymbol \psi}, {\hat H}{\boldsymbol \psi}, \ldots, {\hat H}^{j-1}{\boldsymbol \psi}\}`
の正規直交基底 :math:`V_j = ({\boldsymbol v}_1, \ldots, {\boldsymbol v}_j)` を,
1次元につき1回の行列ベクトル積で作る.

.. math::

   {\hat H} V_j = V_j T_j + \beta_j {\boldsymbol v}_{j+1} {\boldsymbol e}_j^T ,
   \qquad T_j = V_j^\dagger {\hat H} V_j =
   \begin{pmatrix} \alpha_1 & \beta_1 & & \\ \beta_1 & \alpha_2 & \ddots & \\ & \ddots & \ddots & \beta_{j-1} \\ & & \beta_{j-1} & \alpha_j \end{pmatrix} .

近似解は小さな実対称三重対角行列 :math:`T_j` の指数関数で与えられ,
これは固有値と固有ベクトル(LAPACKの ``dstev``)から計算する.

.. math::

   \exp(c_n {\hat H}) {\boldsymbol \psi} \approx |{\boldsymbol \psi}| V_j {\boldsymbol y}(1),
   \qquad {\boldsymbol y}(\sigma) = \exp(\sigma c_n T_j) {\boldsymbol e}_1 .

プログラムでは, 新しいベクトル :math:`{\hat H} {\boldsymbol v}_j` をそれまでの *すべての* 基底ベクトルに対して
直交化する(修正グラム・シュミット法. ベクトルの大部分が取り除かれた場合は繰り返す).
これにより基底は丸め誤差の精度で正規直交に保たれる. ``mmax`` 本のベクトルを保存するのはこのためである.
:math:`V_j^\dagger {\hat H} {\boldsymbol v}_j` の要素のうちエルミート行列ならば0になるもの
(三重対角より上の要素と対角要素の虚部), および対角の隣の要素と :math:`\beta_{j-1}` との差
(エルミート行列では両者は一致する)を, エルミート性の検査に用いる.

**誤差の見積もり.** 上の近似の誤差は厳密に

.. math::

   \exp(c_n {\hat H}) {\boldsymbol \psi} - |{\boldsymbol \psi}| V_j {\boldsymbol y}(1)
   = |{\boldsymbol \psi}| \, c_n \beta_j \int_0^1 d\sigma \,
   y_j(\sigma) \exp[(1-\sigma) c_n {\hat H}] {\boldsymbol v}_{j+1}

である. ここで :math:`y_j` は :math:`{\boldsymbol y}` の最後の要素である. プログラムでは

.. math::

   \varepsilon_j(c_n) = \frac{|c_n| \beta_j}{|{\boldsymbol y}(1)|}
   \int_0^1 d\sigma \, |y_j(\sigma)| \, e^{(1-\sigma) \mu} ,
   \qquad \mu = \max_k {\rm Re} (c_n \theta_k)

を, 結果のノルムに対する相対誤差の見積もりとして用いる.
:math:`\theta_k` は :math:`T_j` の固有値, :math:`Q` の列はその固有ベクトルである.

被積分関数 :math:`|y_j(\sigma)| e^{-\sigma \mu} = |\sum_k Q_{jk} Q_{1k} e^{\sigma (c_n \theta_k - \mu)}|`
は :math:`j` 個の指数関数の和の絶対値であり, その指数の差は最大で
:math:`w = |c_n| (\theta_{\rm max} - \theta_{\rm min})` である.
すなわち :math:`1/w` の尺度で振動もしくは減衰する.
積分は :math:`4 (8 + j + \lceil w / 2 \rceil)` 区間のシンプソン則で計算する.
これにより指数の変化は1区間あたり最大1/2となる.
さらに, 1つおきの点を用いた同じ公式との差を, 数値積分の誤差に対する余裕として結果に加える.
(点の数を固定すると, 振動する被積分関数を零点の近くでのみ評価してしまい,
誤った結果に対して誤差が0であると報告することがありうる.)
:math:`w > w_{\rm max} = \min(2000, 40 + j^2)` では数値積分の代わりに, 上限
:math:`|y_j(\sigma)| e^{-\sigma \mu} \le \sum_k |Q_{jk} Q_{1k}| e^{\sigma {\rm Re} (c_n \theta_k - \mu)}`
を解析的に積分したものを用いる. これは過大な見積もりであり, その結果としてプログラムは
:math:`w \le w_{\rm max}` となるまで次元を増やすかサブステップを短くする
(:math:`\beta_j` が十分小さくこの上限で足りる場合を除く).
これにより失われるものはない. 次元 :math:`j` のクリロフ部分空間が正確であるのは,
:math:`w` が実時間発展では :math:`j` 程度, 虚時間発展では :math:`j^2` 程度までだからである.

:math:`c` が純虚数の場合(実時間発展), 誤差の被積分関数に現れる指数関数はユニタリで :math:`\mu = 0` となり,
:math:`\varepsilon_j` は(丸め誤差のない計算では)数値積分の誤差を除いて誤差の上限である.
数値積分の誤差には厳密な上限を与えていないが, 被積分関数は上記のように十分細かく評価している
(:math:`w > w_{\rm max}` では数値積分を行わず, 上限は厳密である).
それ以外の :math:`c` では, この指数関数のノルムをクリロフ部分空間内での値で置き換えており,
これは真の値より小さいことがある. このとき :math:`\varepsilon_j` は見積もりであって上限ではない
(テストでは実際の誤差は見積もりの最大1.4倍であった).
どちらの場合も丸め誤差は含まれない.

**サブステップの決め方.** 区間の残りの割合を :math:`\rho` (最初は :math:`\rho = 1`),
許容値 ``tol`` を :math:`\epsilon` とする.
行列ベクトル積を1回行うごとに, 残り全体に対する見積もり :math:`\varepsilon_j(\rho c)` を計算する.

-  :math:`\varepsilon_j(\rho c) \le \epsilon \rho` ならば, この次元で時間発展を完了する.
-  そうでなければ, ``mmax`` まで次元を増やす.
-  :math:`j =` ``mmax`` では, :math:`\varepsilon_j(s \rho c) \le \epsilon \rho s` を満たす最大の割合 :math:`s` を,
   :math:`s` を1から減らしながら探し
   (:math:`0.9 [\epsilon \rho s / \varepsilon_j]^{1/(j-1)}` 倍ずつ. ただしこの倍率は0.1から0.9の範囲に制限する),
   ベクトルを :math:`s \rho c` だけ進め, そこから新しいクリロフ部分空間を作り始める.
   ``itermax`` 回の行列ベクトル積を使い切ったときも, その時点の次元が2以上であれば, その次元で同じことを行う.
   :math:`j = 1` では見積もりも許される誤差も :math:`s` に比例し, サブステップを短くしても効果がないので,
   直前のサブステップの終わりで停止する(``status(2) = 1``. 完了したサブステップがなければ ``est(1)`` は0).

サブステップに許される誤差はその長さに比例するので, 見積もりの和(``est(2)``)は :math:`\epsilon` を超えない.
:math:`\beta_j = 0` のとき(クリロフ部分空間が不変部分空間になった場合. いわゆるlucky breakdown),
近似は任意の長さに対して厳密であり, 時間発展は完了する.
:math:`\beta_j` を0とするのは, 繰り返しの直交化によって残りが丸め誤差であると分かった場合のみである.
それ以外に閾値は使っておらず, 小さな :math:`\beta_j` は単に小さな見積もりを与える.

ベクトルのノルムは, 規格化されたベクトルとは別に, その対数として保持する.
各サブステップで :math:`\log |{\boldsymbol y}(1)|` だけ変化させ,
:math:`c` が純虚数の場合は(厳密に :math:`|{\boldsymbol y}(1)| = 1` であるので)まったく変化させない.

**計算量.** 1次元につき行列ベクトル積1回.
次元 :math:`m` のサブステップでは, 直交化のためにベクトルの長さの内積とベクトルの更新が約 :math:`m^2/2` 回,
:math:`m` 個の :math:`T_j` の固有値問題のそれぞれに :math:`O(m^3)` の演算
(合計 :math:`O(m^4)`. ベクトルの長さにはよらない),
誤差の見積もり1回につき最大 :math:`O(j^3)` の演算が必要である.
メモリは :math:`{\boldsymbol \psi}` の他にベクトル ``mmax`` + 2 本である.
許容値を固定したとき, 長い実時間発展に必要な行列ベクトル積の回数は, おおよそ
:math:`|c| \times` (:math:`{\hat H}` のスペクトルの幅) に比例し,
その係数は ``mmax`` を大きくすると小さくなる( :ref:`tutorialexpm` 参照).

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
:math:`k` 個のブロックからなるブロッククリロフ部分空間内の近似解は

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
本ライブラリではlook-aheadは行わない. :math:`\delta_k` または :math:`u_k` が厳密に特異な場合には,
ステータスコードを返して反復を終了する( :ref:`block` 参照).
線形従属な列については, ``komega_bbicg_init`` で始めた場合はステータスコードを返して反復を終了し,
``komega_bbicg_init_defl`` で始めた場合は以下のように取り除く.

.. _blockdeflation:

デフレーション
~~~~~~~~~~~~~~

上の式はすべて, 幅の異なるブロックに対してもそのまま成り立つ.
:math:`V_k`, :math:`W_k` は :math:`m_k` 列, :math:`C_{k+1}` は :math:`m_{k+1} \times m_k`,
:math:`B_k` は :math:`m_{k-1} \times m_k`, :math:`u_k` は :math:`m_k \times m_k`,
:math:`g_k` は :math:`m_k \times s` (右辺ベクトル1本につき1列)である.
``komega_bbicg_init_defl`` はこれを, 右辺ベクトルと反復の途中の両方で使う.

**右辺ベクトル.**
:math:`B` の列を与えられた順に処理する(ピボット選択はしない).
列 :math:`{\boldsymbol b}_j` を, それまでに採用した :math:`V_1` の列に対して直交化する.
残った部分 :math:`{\boldsymbol e}_j` のノルムが :math:`\tau \|{\boldsymbol b}_j\|` より大きければ,
規格化して :math:`V_1` に加え, そうでなければ捨てる.

.. math::

   B = V_1 C_1 + E, \qquad \|{\boldsymbol e}_j\| \le \tau \|{\boldsymbol b}_j\| .

ここで :math:`V_1` は :math:`m_1 \le s` 列, :math:`C_1` は :math:`m_1 \times s`,
:math:`\tau = \max({\tt deftol}, 100\, s\, \varepsilon)` である.
判定は各列のノルムに対する相対値で行うので, 列のスケールには依らない.
ゼロの列は :math:`{\boldsymbol e}_j = 0` として捨てられる.
ソルバーが解くのは :math:`(z - {\hat H}) X = V_1 C_1` である.
:math:`g_1 = C_1` は元の右辺ベクトル1本につき1列をもつので,
:math:`x` は元の列に対する結果が元の順に並んだものになり, 復元の操作は要らない.
従属な列には対応する解の線形結合が, ゼロの列にはゼロが入る.
失われるのは :math:`(z - {\hat H})^{-1} E` である.
列 :math:`j` の真の残差は :math:`V_{k+1} g_{k+1}(:,j) + {\boldsymbol e}_j` であり,
ソルバーはそのノルムの上界 :math:`\|g_{k+1}(:,j)\| + \|{\boldsymbol e}_j\|` を報告する.
閾値と比較するブロックの残差ノルムは, この上界の2乗和の平方根を元の :math:`B` のフロベニウスノルムで割ったものである.
:math:`\|{\boldsymbol e}_j\|` は開始時に正確にわかっているので, この上界に追加の計算は要らない.
:math:`{\tt deftol}` が閾値以下であれば, 捨てた部分が収束を妨げることはない.
閾値より大きいと妨げることがあり, その場合は残差の残りの部分が閾値以下になった時点で報告する(ステータス ``6``).
影のブロックも同じ方法で圧縮し, そのランクが :math:`m_1` と異なる場合
(および後で述べるブレークダウンに近い場合)は :math:`V_1` で置き換える.

**反復の途中で取り除く列.**
:math:`V_k` の漸化式, したがって残差 :math:`V_{k+1} g_{k+1}` は, 左のブロックをどう選んでも正確に成り立つ.
:math:`W` に依存するのは :math:`A_k` と :math:`B_k` だけである.
:math:`N_k = {\hat H} V_k - V_k A_k - V_{k-1} B_k` の列を順に直交化して
:math:`N_k = V_{k+1} C_{k+1} + E_k` と書く. :math:`E_k` の列 :math:`{\boldsymbol e}_i` は,
:math:`V_{k+1}` に加えなかった列の残りである(他の列ではゼロ). このとき :math:`C_{k+1}` は長方形になる.
:math:`y_k(z) = u_k(z)^{-1} g_k(z)` とすると, 右辺ベクトル :math:`j` の残差は
:math:`V_{k+1} g_{k+1}(:,j) + E_k\, y_k(:,j)` になる.
列 :math:`i` を取り除くのは次の2つの場合である.

(a) 丸め誤差の水準: :math:`\|{\boldsymbol e}_i\|` が, ブロック内の直交化の前のその列のノルムと,
    その列を作る3つの項(:math:`{\hat H} V_k` の列, :math:`A_k` と :math:`B_k` の列 :math:`i`)のノルムのうち最大のものの
    :math:`100\, s\, \varepsilon` 倍以下である.
(b) 小さく, 結果に影響しない: :math:`\|{\boldsymbol e}_i\| \le \sqrt{\varepsilon}\, h` であり
    (:math:`h` はそれまでのすべての反復の :math:`{\hat H} V` と :math:`{\hat H}^\dagger W` の列のノルムの最大値で,
    :math:`{\hat H}` のノルムの下界である),
    かつ :math:`\|{\boldsymbol e}_i\|\, \eta_i \le 0.1\, {\tt threshold}\, \|B\|_F / s` である.
    :math:`\eta_i` は行 :math:`(\max_z |y_k(i,j)|)_{j=1,\dots,s}` のノルムである(要素ごとにシフトについての最大値をとる).

ここには利用者が指定する許容値はない.
(b) が必要なのは, 浮動小数点演算では, クリロフ部分空間が尽きた方向が,
その列自身の項の丸め誤差の水準まで小さくなるとは限らないためである.
非正規な :math:`{\hat H}` では, それ以前のブロックの誤差が増幅される.
そのような列を残すと, 丸め誤差でできた基底ベクトルになる.
非正規な乱数行列を多数試した計算では, これにより誤差が閾値をはるかに超える解が収束として報告された
(デフレーションなしのソルバーでも, ステータス ``6`` で止まらなかった場合に起こった).
(b) の2つ目の条件により, 列を取り除くのは, すべてのシフトの残差のブロックに対するその寄与(:math:`\|B\|_F` に対する比)が,
閾値のうち1列に割り当てた分の10分の1以下の場合に限られる
(幅が増えることはないので, 取り除かれる列は全部で :math:`s` 本以下である).
1つ目の条件は, まだクリロフ部分空間の本来の方向である列を基底に残すためのものである.

取り除いた部分を忘れるわけではない.
後の反復では, :math:`{\boldsymbol e}_i` は右辺ベクトル :math:`j` の残差に係数 :math:`c_i(j,z)` を伴って現れる.
この係数は :math:`y_k(i,j)` から始まり, 後の反復の解の方向
:math:`P_K = (V_K + P_{K-1} B_K) u_K^{-1}` がそれ以前の方向を含むために変化する.

.. math::

   B - (z - {\hat H}) X_K = V_{K+1} g_{K+1} + E + \sum_i {\boldsymbol e}_i\, c_i(:,z), \qquad
   \gamma_i \leftarrow \gamma_i\, u_{K-1}^{-1} B_K, \quad c_i \leftarrow c_i + \gamma_i\, y_K \quad (K > k).

列を取り除いた反復 :math:`k` では, 行ベクトル :math:`\gamma_i` は :math:`i` 番目の単位ベクトル, :math:`c_i = y_k(i,:)` である.
:math:`E` は右辺ベクトルから捨てた部分である.
ソルバーはこれらの小さな量(取り除いた列とシフトごとに長さ :math:`m_K` の行が1本)を追跡し,
右辺ベクトル :math:`j` の残差ノルムとして上界

.. math::

   \|g_{K+1}(:,j)\| + \|{\boldsymbol e}^{(1)}_j\| + \sum_i \|{\boldsymbol e}_i\|\, |c_i(j,z)|

を報告する(:math:`{\boldsymbol e}^{(1)}_j` は右辺ベクトルそのものから捨てた部分).
残りの部分が収束した時点で, 取り除いた部分だけで閾値を超えている場合は, ステータス ``6`` を返す. 収束として報告することはない.

**左のブロック.**
新しい左のブロックは, 規則 (a) で同じように扱う.
右のブロックが列を失った反復では, (b) の大きさの条件
:math:`\|{\boldsymbol e}_i\| \le \sqrt{\varepsilon}\, h` も使う
(右の漸化式も残差も, 左のブロックから取り除いた部分には依存しない).
新しい2つのブロックの幅が同じであれば, :math:`\delta_{k+1}` は再び正方行列になり,
幅の狭いブロックLanczos過程として反復を続ける.
エルミートな :math:`{\hat H}` で影のブロックを :math:`B` にとった場合は, 通常こうなる.

**始め直し.**
非エルミートな :math:`{\hat H}` では, 右のブロックが列を失っても左のブロックは失わないこと
(右辺ベクトルのある線形結合が右不変部分空間に達した場合), あるいはその逆がある.
このとき :math:`\delta_{k+1}` は長方形になる. もう一方のブロックからも列を取り除くと,
そのブロックの漸化式が壊れ, 短い漸化式が前提とする, それ以前のブロックとの双直交性も失われる
(数値実験では残差が際限なく増大した).
そこでソルバーは過程を始め直す. すべてのシフトの残差は同じブロック :math:`V_{k+1}` を用いて
:math:`V_{k+1} g_{k+1}(z)` と書けるので, 残っている問題は, 右辺ベクトルを :math:`V_{k+1}`,
:math:`C_1` の代わりの係数を :math:`g_{k+1}(z)` とする, 再びシフト付きのブロック方程式である.
ソルバーは :math:`W_{k+1} = V_{k+1}` とおき, それ以前のブロックを忘れて(:math:`B_{k+1} = 0`, :math:`d_k = 0`)
反復を続ける. :math:`x` と :math:`g` は保持する(:math:`B_{k+1} = 0` なので, 係数 :math:`c_i` はそれ以後変化しない).
これは正確であるが, それまでに作ったクリロフ部分空間は捨てるので,
その時点以降の収束はリスタートした方法のものになる.

ブレークダウンに近い場合も同じようにする. 新しい2つのブロックの幅が同じでも,
:math:`(W_{k+1}^\dagger V_{k+1})^{-1}` のフロベニウスノルムが :math:`10^5` を超える場合である
(どちらのブロックも列が正規直交なので, このノルムは :math:`\sqrt{m}` 以上であり,
一方のブロックのある方向がもう一方のブロックにほぼ直交するとき大きくなる).
後の反復の係数とその丸め誤差は, このノルムとともに大きくなる.
先読み(look-ahead)は行わないので, 残差を正確に保ったまま対処する方法は始め直しである.
プログラムが与えた影のブロックも開始時に同じ方法で調べ, ノルムがこの限度を超えていれば :math:`V_1` で置き換える.
この判定のために, 反復ごとに2つのブロックの積が1回増える(内積 :math:`m^2` 個. MPIプログラムでは集計が1回).
:math:`10^5` という値は経験的なものである. :ref:`block` の末尾の注意に述べる多数の計算では, 限度を :math:`10^2` にすると
始め直しが多くなって ``itermax`` で終わる計算が増え, :math:`10^6` では閾値を超える残差が1件見逃された.

列が1本も残らなくなったとき, クリロフ部分空間は不変部分空間であり, 残差は取り除いた部分である.
反復は収束として終了するか, それだけで閾値を超えている場合はステータス ``6`` で終了する.

判定はすべて, MPIプログラムの全プロセスについて集計した量(ノルムとグラム行列)から行うので, どのプロセスでも同じになる.
列が取り除かれておらず, 始め直しも起きておらず, 開始時に影のブロックが置き換えられていない間は,
:math:`x` と残差ノルムの演算はデフレーションなしのソルバーとビット単位で一致する.
