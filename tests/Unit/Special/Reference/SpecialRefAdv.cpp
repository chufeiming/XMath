/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialRefAdv.cpp
 *  模块:   tests/Unit/Special/Reference（O1 强 oracle：MPFR 参照实现）
 *  职责:   L7 第二批七族的**独立**高精度参照值（≥ 200 位）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **逐族的"参照路径 vs 被测路径"**（纪律：两边必须走**不同的算法路径**，
 *      否则只能查出常数与舍入错，查不出公式本身的错）：
 *
 *      | 族         | 参照（本文件）                              | 被测（src/Special）      |
 *      |------------|--------------------------------------------|--------------------------|
 *      | Bessel J   | 整数阶 mpfr_jn；一般阶 0F1 级数            | 0F1 级数 + 积分表示      |
 *      | Bessel Y   | **四条公式互异路径按区分派**（见下）        | ν-正则级数（整数阶）+ 反射式（一般阶小 x）+ Schläfli 积分（大 x）|
 *      | Bessel I   | 0F1 级数                                   | 0F1 级数（x≤30）+ 渐近    |
 *      | Bessel K   | **调和数级数**（整数阶）/ 反射（一般阶）    | **积分表示**              |
 *      | 超几何      | 直接级数                                   | 级数 + Pfaff/Kummer 变换  |
 *      | Elliptic   | **超几何级数 / Appell 级数**                | **AGM / 求积**            |
 *      | Carlson    | **定义式积分（MPFR 求积，u 替换）**         | **DD 迭代 + 2 的幂缩放**   |
 *      | Ei / E1    | **幂级数**                                 | 级数 / 连分数              |
 *      | Si/Ci/Fresnel | **幂级数**                              | **分段 Gauss–Legendre**   |
 *      | ζ          | MPFR 内建 mpfr_zeta                         | **Euler–Maclaurin**        |
 *      | η          | (1−2^{1−s})·mpfr_zeta                      | (1−2^{1−s})·自算 ζ         |
 *      | RSZ        | **Euler 变换交错级数 + 复数 logΓ**         | 复数 Euler–Maclaurin        |
 *      | Lambert W  | **Newton** + 残差自检                       | Halley + Puiseux 初值      |
 *      | 常量       | MPFR 内建 const_* + exp(1)                  | 硬编码位模式 + 十进制串     |
 *      | Glaisher   | 函数方程 + ζ′(2)（MPFR Euler–Maclaurin）    | 函数方程 + ζ′(2)（双精度）   |
 *
 *      **为什么自建复数层**：MPFR 4.2.2 **没有**复数 API（实测 `/usr/include/mpfr.h`
 *      内无任何 complex 相关导出）⇒ ζ(1/2+it) 与 log Γ(1/4+it/2) 只能用实数 MPFR
 *      原语自建复数四则 / exp / log 来算。
 *
 *      **Euler 变换的交错级数**（RSZ 参照的核心，rev3 起取代 Hasse 级数）：
 *          η(s) = Σ_{n≥0} (−1)^n (n+1)^{−s} = Σ_{k≥0} (−1)^k Δ^k a_0 / 2^{k+1}
 *          ζ(s) = η(s) / (1 − 2^{1−s})
 *      该式对**任意** s ≠ 1 收敛（几何收敛，项 ~ 2^{−k}），与被测的 Euler–Maclaurin 是
 *      **完全不同的算法**；其正确性由"实 s 上与 mpfr_zeta 对账"自证（见
 *      SelfCheckMaxRelDiff）。
 *
 *      **阴性结论**：① η 的参照与被测共用代数关系 η=(1−2^{1−s})ζ（无第三方 oracle）；
 *      ② Glaisher 与被测同族（函数方程 + ζ′(2)）；③ Bessel I 的参照与被测
 *      x≤30 段共用 0F1 级数公式（但实现与精度独立；K/Y/椭圆/Carlson/RSZ 等段
 *      均为**不同算法**）；④ **Bessel Y 一般阶曾与被测共用反射恒等式** ⇒
 *      **rev10 已消除**：参照改为按区分派到四条公式互异的路径（自检第 ⑩–⑫ 项
 *      逐条互相对账）；⑤ Π(n,m) 的 n≤0 段由 RJ 恒等式覆盖
 *      （与 n∈(0,1) 段的 Appell 级数是两条不同路径）。
 *
 *      **奇异点的处置（rev12）**：公共头的 `@retval XM_DOMAIN` 是**唯一权威**——
 *      被测侧在该点报 XM_DOMAIN，参照侧在该点必须报**非有限**。若参照在那里给
 *      一个**有限值**，它就是"静默给错值"（实测 13 处，见变更记录 rev12）⇒ 判据
 *      链会把这个错值当**真值**去比 ⇒ **假绿**。⇒ 参照的导出层（`XxxRef`）带
 *      **奇异守卫**；守卫的**依据**逐条抄自公共头，不另立标准。
 *
 *      **精度**：工作精度统一 **2048 位**（≥ 200 位要求；级数峰值相消需额外位）。
 *  依赖:   SpecialRefAdv.h、<mpfr.h>
 *  导出:   xmrefadv::*
 *  不变量: 全部参照值为"正确舍入到 double"（MPFR_RNDN）
 *  线程:   每次调用独立取用的 MPFR 变量（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：MPFR 参照）
 *      2026-10-21  rev2  重写：删除占位/错误实现；补 Hasse 复数 ζ、MPFR
 *                         Gauss–Legendre、Appell 级数、调和数级数 K
 *      2026-10-21  rev3  补常量十进制真值串的现算路径（`ConstDigits`）；ζ′(2)
 *                         的 Euler–Maclaurin 尾项改**通用公式**（8 项修正）
 *                         ⇒ 截断由原实现的 ~1e−19 降到 ~1e−60，足以核对被测侧
 *                         110 位十进制串；新公式前两项与原硬编码项逐位一致。
 *                         **rev3 自查抓到的坑**：尾项的 N^(−(2k+1)) 用
 *                         `mpfr_div_ui(nPow, N, 1)` 求"1/N"——而 `mpfr_div_ui` 的
 *                         语义是 **op1/op2** ⇒ 实际得到 N/1 ⇒ 尾项偏大 5.9e−4
 *                         （Glaisher 相对误差 3e−5）。现改为**直接算幂**
 *                         （`mpfr_ui_pow_ui` + `mpfr_ui_div`）⇒ 不再有初值方向问题。
 *      2026-10-21  rev4  ① 修 **Ci 级数首项**（−x²/2 ⇒ −x²/4；错值把整条
 *                         级数放大 2 倍，负责人 A-041）；② 修 **Ei / E1 级数的
 *                         双重除法**（递推已含 1/k²，循环里又除一次 k² ⇒ 每项
 *                         多除一个 k²）；③ `SelfCheck()` **补 Ci/Ei/E1 的独立
 *                         路径交叉校验**（级数 vs MPFR 求积）并把自检的相对差
 *                         判定从 double 改为 **MPFR 精度**（否则 <1e−16 的偏差
 *                         一律显示为 0 ⇒ 判据空洞）；④ ζ′(2) 的 N 取 20000
 *                         （实测：N=20000 与 N=200000 的尾项互相校验到 1.6e−63；
 *                         **N=2000 与 N=20000 在第 48 位不一致（1.14e−48），
 *                         原因未查明** ⇒ 取已互验的 N=20000）。
 *      2026-10-22  rev5  ① 修 **Fresnel C/S 参照的 x⁴ ⇒ x⁸**（`mpfr_mul` 多做
 *                         一次 ⇒ 判据侧缺陷：被测侧 Fresnel 才是对的）；② 修
 *                         **Fresnel S 首项因子**（(π/2)² ⇒ (π/2)¹）；③ 补
 *                         `ConstDigitsCheck`（常量十进制串的**数值**口径核对）
 *                         并把容差判据改为**严格小于** 10^(−D) ⇒ 末位错 1 必越界。
 *      2026-10-22  rev6  ① **ζ′(2) 的 Bernoulli 硬编码表在 k=7 处错了一个因子 7**
 *                         （表值 7/12 应为 B_14/14 = 1/12）⇒ 旧路径的 ζ′(2) 错
 *                         在 ~1.6e−63 ⇒ **Glaisher 的十进制串在第 ~51 位起与真值
 *                         不符**（被测侧与参照侧同源于此 ⇒ 判据才能抓到它）。
 *                         现改为 **B_{2k} 现算**（B_{2k} = (−1)^{k+1}·2·(2k)!·ζ(2k)/
 *                         (2π)^{2k}，ζ 由 MPFR 内建给出）+ **H_{2k−1} 直接求和**，
 *                         修正项 8 → 20 项 ⇒ 截断 ~1e−158。
 *                         ② 记 **rev4 的"未查明异常"的真正原因**：N = 2000 与
 *                         N = 20000 在第 48 位不一致，是因为 **N = 2000 配 8 项修正
 *                         的截断本身就是 ~1.2e−48**（不是算法缺陷）。
 *                         ③ **自查抓到的自身 bug**：`B_{2k}` 现算时把系数误乘成
 *                         `2k`（应为 2）⇒ k ≥ 2 的系数整体偏 k 倍（ζ′(2) 错在
 *                         ~9e−23）⇒ 由"独立中心差分 vs A_pub 反推"的第三路对账
 *                         抓出（探针 `build/wave/l7probe8/10.cpp`，不进仓）。
 *      2026-10-22  rev7  ① **修 Appell 级数（Π 的参照路径）的收敛判据**（判据侧缺陷）：
 *                         判据原看 **m 分量** `A_{p+1}·m^{p+1}` ⇒ **m = 0 时首轮即
 *                         退出** ⇒ 整条 n 依赖被丢弃 ⇒ 参照对**所有 m=0 的点**返回
 *                         π/2，与闭式 `Π(n,0) = π/(2√(1−n))` 矛盾（n=0.75 应为
 *                         π、n=0.9 应为 4.9672941328980507）⇒ **被测侧的 AGM/求积
 *                         实现是对的，参照是错的**。现改为看**整项** `A_{p+1}·C_{p+1}`。
 *                         ② **未收敛不输出**：撞项数上限 ⇒ 返回 false ⇒ 改走 Carlson
 *                         RJ 恒等式（该恒等式对全部 n<1 成立）⇒ 不用截断的级数和
 *                         冒充结果。
 *                         ③ **自检补两项**：⑧ Π(n,0) vs 闭式 π/(2√(1−n))；
 *                         ⑨ Appell vs RJ 恒等式在 n∈[0,1)×m 网格（**含 m=0**）
 *                         —— 旧第 ③ 项只取 (0.5, 0.3) 单点 ⇒ m=0 缺陷完全不可见。
 *                         ④ **自检接线**：`SelfCheckMaxRelDiff()` 此前**从未被任何
 *                         测试调用**（死代码）⇒ 文件头宣称的"自证"实际不存在
 *                         ⇒ 现接入 `TestSpecialRefAdv.cpp` 的新套件
 *                         `SpecialRefAdvSelfCheck`（判据侧自己的咬合力必须被执行，
 *                         否则下一任接手者看不到判据自己的失效）。
 *      2026-10-22  rev9  ① **Carlson 族的 GL 节点数 32 ⇒ 64**（判据侧缺陷）：
 *                         参照**自身**的求积截断误差在 32 节点时于 RD 族最大达
 *                         1.109e−15（= **5.0 个 double-ULP**；130 个受测点里 11 个
 *                         > 1 ULP；最坏点
 *                         (13.519577506549844, 16.710841188597595, 19.251452837709817)
 *                         差 **9 ULP**）⇒ **判据自身的误差已侵入 8 ULP 判决带**
 *                         ⇒ 残留的那条失败**归属判据侧**（被测实现命中真值 0 ULP）。
 *                         节点数 48 起截断误差 ≤ 2.263e−22、64 起 ≤ 3.032e−31
 *                         ⇒ 取 64（对判决带留 15 个数量级余量）。
 *                         ② **规则进程内缓存**（函数内 `static const`）：规则构建
 *                         （64 节点 × 80 次 Newton × 2048 位）是本参照的主要耗时，
 *                         每次调用重建会把运行时间放大两个数量级。
 *                         ③ 上述数字由负责人自建 MPFR 探针实测
 *                         （build/wave/owner/carlson_gl_probe.cpp，不进仓）；
 *                         **量具先自检**：三族齐次归一化闭式 9 条全中，且探针的
 *                         GL(32) 与本参照在 RF/RD 的 130 个点、RJ 的 160 个点上
 *                         **逐位相同** ⇒ 两边互证。
 *      2026-10-23  rev10 **Bessel Y 的参照改为"按区域分派的四条公式互异路径"**
 *                         （负责人 2026-10-23 比对：原参照在一般阶走反射式，与被测
 *                         实现的反射路径**同源** ⇒ 公式级错误会互相抵消 ⇒ 假绿）：
 *                         ① 整数阶 ⇒ `mpfr_yn`；② x ≤ 3（或 x ≤ |ν|）⇒ **Schläfli
 *                         积分**（DLMF 10.9.5，MPFR 分段 Gauss–Legendre 求积）；
 *                         ③ 3 < x < 60 ⇒ **反射式**；④ x ≥ 60 ⇒ **Hankel 渐近**
 *                         （DLMF 10.17，最小项处截断）⇒ **每个对账点上参照与被测
 *                         的公式都不同源**。三条新路径各有**自检项**（第 ⑩–⑫ 项）：
 *                         积分 vs mpfr_yn、渐近 vs mpfr_yn、三路径互相对账。
 *                         新增 `BesselYCondFactor`：参照侧独立算的**相消放大因子** κ
 *                         （= 中间量之和 / 分子）⇒ 供 ILLCOND 区的误差界判据当基线。
 *      2026-10-23  rev11 **修参照侧的两处 NaN 缺陷**（实测驱动）：
 *                         ① **Hankel 渐近路径的累加器 `p` / `q` 必须显式清零** ——
 *                         **MPFR 4.x 的 `mpfr_init2` / `mpfr_inits2` 把变量初始化为
 *                         NaN（不是 0）** ⇒ 旧代码靠隐式清零 ⇒ p、q 从第一项起就是
 *                         NaN ⇒ **整条渐近路径返回 NaN**（实测 ν = 0/±1e−3/±0.1/±0.7
 *                         × x = 60/100/1000 **全部** NaN；因整数阶走 `mpfr_yn`
 *                         分派 ⇒ 该缺陷只对**非整数阶**可见 ⇒ 与交接单记录的症状
 *                         「新渐近路径对非整数 ν 返回 NaN」吻合）。
 *                         ② **自检的 NaN 守卫** —— 自检用 `std::fmax` 聚合各对账项，
 *                         而 **`fmax(x, NaN) == x`** ⇒ NaN 被**静默吞掉** ⇒ ①的
 *                         NaN 路径自检**照样绿** ⇒ 自检对整条 NaN 路径完全无感
 *                         ⇒ `RelDiffMP` 现在把 NaN 折成 1e300 哨兵 ⇒ 该项**必然红**。
 *      2026-10-23  rev12 **全族参照的奇异守卫 + NaN 感知的聚合**（负责人第二轮
 *                         判据级改造：① 审计其余六族的参照有限性；② 把"参照非有限
 *                         ⇒ 静默跳过"改成显式失败；③ 全仓扫 `fmax`/`fmin` 聚合）：
 *                         ① **奇异守卫**（落在导出的 `XxxRef` 层）——公共头的
 *                            `@retval XM_DOMAIN` 是**唯一权威**，参照必须在那些点
 *                            上报**非有限**，否则就是"静默给错值"：K(1) ⇒ +∞、
 *                            E(1) ⇒ **精确 1**、Π(n=1, ·) ⇒ +∞、Π(n>1, ·) ⇒ NaN、
 *                            RJ(p=0) ⇒ +∞、1F1(b≤0) / 2F1(c≤0) / 2F2(c 或 d≤0)
 *                            ⇒ NaN、W(x<−1/e 或 W₋₁ 且 x≥0) ⇒ NaN；Ei(0) ⇒ −∞、
 *                            E1(0) ⇒ +∞、Ci(0) ⇒ −∞、ζ(1) ⇒ +∞ 由"碰巧非有限"
 *                            改为**显式**守卫。**实测的旧行为（13 处静默错值：
 *                            12 处有限错值 + 1 处形态错）**：
 *                            K(1)=8.1245117941157972、E(1)=1.0000006250009765、
 *                            Π(1,1)=21629923.284047298、Π(1,0.5)=11765.409625859356、
 *                            RJ(p=0)=11.571907772842852、1F1(b=0)=1、1F1(b=−1)=0、
 *                            2F1(c=0)=1、2F1(c=−1)=0.5、2F2(c=0)=2F2(d=0)=1、
 *                            W₋₁(−1)=941.46183106453884、
 *                            **W₀(−1)=−∞（形态错：把"无实解"写成了"发散"）**。
 *                         ② **NaN 感知的聚合**：新增 `MaxNaNAware`（**传播** NaN）
 *                            并替换全部 18 处 `std::fmax` 聚合（自检的"取最坏值"）
 *                            ⇒ NaN 不再被静默吞掉；`RelDiff`（double 版）与
 *                            `RelDiffMP` 均改为**传播 NaN**（rev11 的 1e300 哨兵
 *                            折成有限值 ⇒ NaN 与"真的很大"不可区分）。
 *                         ③ **Bessel 四族也补上守卫**（公共头 Bessel.h：x ≤ 0 ⇒
 *                            XM_DOMAIN）——实测该族的参照在这些点上**已经**是非有限
 *                            （K(0.5,0)=+∞、Y(0,0)=−∞、J/I(0.5,−1)=NaN）⇒ 但属
 *                            **副作用**而非契约 ⇒ 现改为**显式**守卫并纳入契约套件
 *                            （守卫覆盖**全部八族**，因为 `CheckTrueBound` 是八族共用）。
 *============================================================================*/

#include "SpecialRefAdv.h"

#include <mpfr.h>

#include <cmath>
#include <cstdio>
#include <climits>
#include <limits>

namespace {

/// 工作精度（位）：≥ 200 位要求；2048 位覆盖级数峰值造成的相消
constexpr mpfr_prec_t kP = 2048;

/// 级数求和的终止判据（相对当前和的二进制指数差）
constexpr long kSeriesExpGap = 800;

/// Y 的**区域分派阈值**：x ≤ 该值 ⇒ 参照走 Schläfli 积分（被测走反射式 ⇒ 公式互异）
/// @note 取 3 与被测侧的 `kBesselSeriesLimit`（级数路径的上界）对齐 ⇒ 分界线两侧
///       参照与被测各走各的公式 ⇒ **每个对账点上公式都不同源**。
constexpr double kYIntegralLimit = 3.0;

/// Y 的**区域分派阈值**：x ≥ 该值 ⇒ 参照走 Hankel 渐近（被测走 Schläfli 积分）
/// @note 渐近级数在最小项处截断 ⇒ 末项 ~ e^{−2x}·√(4πx) ⇒ x = 60 处 ≲ 2e−51
///       （相对误差 ≲ 1e−49）⇒ 远低于 1e−40 的参照口径要求。
constexpr double kYAsymLimit = 60.0;

/// 取一个 MPFR 值的**二进制指数**（对 0 **安全**）
/// @param[in] v 待取指数的值
/// @return 二进制指数（0 ⇒ 返回一个安全的极小值）
/// @note **为什么不能直接用 `mpfr_get_exp`**：MPFR 4.2.2 对 0 返回
///       `MPFR_EXP_MIN`(= LONG_MIN) ⇒ 与 `kSeriesExpGap` 相减会**有符号溢出**
///       （实测溢出成 +9.2e18）⇒ 收敛判据**恒真** ⇒ 级数在第一轮就被截断。
///       **命中案例**：1F1(1;2;−2) 的前两项恰为 1 与 −1 ⇒ 部分和**恰为 0**
///       ⇒ 参照返回 0（真值 0.43233235838169365）⇒ **判据侧缺陷**
///       （L7 组员报告、负责人 2026-10-22 定位与复核）。
///       ⇒ 一律走本函数：0 返回 `MPFR_EXP_MIN/2`（离 LONG_MIN 足够远 ⇒ 相减不溢出）
///       ⇒ 判据在"和恰为 0"时**不**误判为已收敛。
/// @note **本函数只防"判据恒真"这一个失效模式**；"和相消为 0"时判据会**一直不成立**
///       ⇒ 级数跑到项数上限（慢但**不算错**）。**相消区的正确判据**见
///       `SeriesNegligible`（以 Σ|项| 为尺度）。
long SafeExp(mpfr_srcptr v)
{
    if (mpfr_zero_p(v)) {
        return static_cast<long>(LONG_MIN / 2);
    }
    return mpfr_get_exp(v);
}

/// 级数收敛判据：当前项相对**绝对值和**是否已可忽略
/// @param[in] term   当前项
/// @param[in] absSum Σ|项|（单调不减 ⇒ 加入首项后恒 > 0）
/// @return 该项是否可忽略
/// @note **为什么以 Σ|项| 为尺度、而不是「和」**：部分和可能因相消**恰为 0**
///       （1F1(1;2;−2) 的前两项 1 与 −1）⇒ 相对"和"判会踩上 `mpfr_get_exp(0)`
///       的 LONG_MIN 溢出（见 `SafeExp` 的注）⇒ 判据恒真 ⇒ **提前截断**。
///       ⇒ 相消区必须以**绝对值和**为尺度（教科书口径：项相对累计幅值可忽略）。
bool SeriesNegligible(mpfr_srcptr term, mpfr_srcptr absSum)
{
    if (mpfr_zero_p(term)) {
        return true;
    }
    if (mpfr_zero_p(absSum)) {
        return false;   /* 尚无尺度 ⇒ 不能判可忽略 */
    }
    return SafeExp(term) < (SafeExp(absSum) - kSeriesExpGap);
}

/// Appell 级数的项数上限（未收敛 ⇒ **不输出截断值**，改走 Carlson RJ 恒等式）
/// @note |n| → 1 时项 ~ |n|^p ⇒ 收敛速度按 1/(1−|n|) 变慢；400000 项对应
///       |n| ≲ 0.9993。**上限不是收敛判据**：撞上限时必须报"未收敛"，
///       不能拿截断的级数和冒充结果（那正是本次修掉的缺陷的同族形态）。
constexpr int kPiSeriesMaxTerms = 400000;

/// 取正确舍入的 double
double ToD(mpfr_srcptr x)
{
    return mpfr_get_d(x, MPFR_RNDN);
}

/// NaN 感知的"取大者"（**显式传播 NaN**）
/// @param[in] a 左值
/// @param[in] b 右值
/// @return 任一操作数为 NaN ⇒ 返回 NaN；否则返回 `max(a,b)`
/// @note **为什么不能用 `std::fmax`**：IEEE 754 的 `fmax(x, NaN) == x`
///       ⇒ NaN 被**静默吞掉** ⇒ ① "取宽者"的界聚合（`max(abs, rel·|v|)`）会把
///       NaN 分量悄悄换成另一个分量 ⇒ 界被**悄悄收紧** ⇒ **假绿方向**；
///       ② "取最坏值"的自检聚合会让 NaN 项**完全不可见**（本仓实测：参照整条
///       路径返回 NaN 时，自检照样"绿"）。
///       ⇒ 本助手**传播** NaN ⇒ 判据链上任何 NaN 都会一路传到断言并**变红**。
double MaxNaNAware(double a, double b)
{
    if (std::isnan(a) || std::isnan(b)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::fmax(a, b);
}

/// 相对差（分母取两者模的较大者）
/// @note **NaN 显式处理（rev12）**：旧版用 `std::fmax` 取尺度 ⇒ `fmax(NaN, x) == x`
///       ⇒ NaN 被吞掉；而 `fabs(a−b)` 在 `inf − inf` 时也是 NaN ⇒ **返回值可能是
///       NaN** ⇒ 再被聚合吞掉 ⇒ 整条路径的失败不可见。现改为**传播 NaN**。
double RelDiff(double a, double b)
{
    if (std::isnan(a) || std::isnan(b)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double s = std::fmax(std::fabs(a), std::fabs(b));
    if (s <= 0.0) {
        return 0.0;
    }
    const double r = std::fabs(a - b) / s;
    if (std::isnan(r)) {
        /* inf − inf ⇒ NaN（不可判定的相对差）⇒ 显式报 NaN，不折成有限值 */
        return std::numeric_limits<double>::quiet_NaN();
    }
    return r;
}

/// 相对差（**MPFR 精度**，不经 double ⇒ 能查出远小于 1e−16 的偏差）
/// @note 自检用它而不是 `RelDiff(ToD(a), ToD(b))`：后者先舍入到 double ⇒ 偏差
///       小于 1e−16 时一律显示为 0 ⇒ 判据空洞（这正是"参照侧缺陷能潜伏"的成因）。
double RelDiffMP(mpfr_srcptr a, mpfr_srcptr b)
{
    mpfr_t d;
    mpfr_t s;
    mpfr_init2(d, kP);
    mpfr_init2(s, kP);
    mpfr_sub(d, a, b, MPFR_RNDN);
    mpfr_abs(d, d, MPFR_RNDN);
    mpfr_abs(s, a, MPFR_RNDN);
    mpfr_abs(s, s, MPFR_RNDN);
    double r = 0.0;
    if (mpfr_zero_p(s)) {
        r = mpfr_zero_p(d) ? 0.0 : 1.0e300;
    } else {
        mpfr_div(d, d, s, MPFR_RNDN);
        r = mpfr_get_d(d, MPFR_RNDN);
        /* ⚠ **NaN 守卫（rev11 建、rev12 改形态）**：MPFR 的 NaN 会被 `std::fmax`
         * **静默吞掉**（`fmax(x, NaN) == x`）⇒ 自检的聚合 `d = max(d, RelDiffMP(a,b))`
         * 对 NaN 完全无感 ⇒ **参照路径整条返回 NaN 时自检照样"通过"**
         * （实测：Hankel 渐近路径的累加器未清零 ⇒ 全 NaN ⇒ 自检仍绿）。
         * rev11 把 NaN 折成 1e300 哨兵（有限值）；**rev12 改为直接传播 NaN** ——
         * 折成有限值会让"NaN"与"真的很大"不可区分（1e300 也可能是合法的相对差
         * 上界），而传播 NaN 的语义更准（"不可判定"）且同样让该自检项**必然红**
         * （`relDiff >= 0.0` 对 NaN 为假 ⇒ 断言失败）。
         */
        if (mpfr_nan_p(d)) {
            r = std::numeric_limits<double>::quiet_NaN();
        }
    }
    mpfr_clear(d);
    mpfr_clear(s);
    return r;
}

/// 是否整数阶
bool IsInt(double nu)
{
    return (std::fabs(nu) < 1.0e9) && (std::floor(nu + 0.5) == nu);
}

/// 是否**非正整数**（0、−1、−2、…）——超几何下参数的**极点**位置
/// @note **依据**：公共头 `XMath/Special/Hypergeometric.h` 的 `@retval XM_DOMAIN`
///       逐字抄录——「b 为 0 或负整数（分母出现零）」/「c 为 0 或负整数」
///       /「c 或 d 为 0 或负整数」⇒ 这三点上的函数**无定义**（级数分母为零）。
/// @note **为什么要判"非正整数"而不是"≤ 0"**：b = 0.5 是完全正常的下参数
///       ⇒ 用 `b <= 0` 判会把一堆正常点误判成奇异点。
bool IsNonPositiveInt(double v)
{
    return std::isfinite(v) && (std::floor(v) == v) && (v <= 0.0);
}

/// ln(2π)（MPFR 4.2.2 **没有** mpfr_const_log2pi ⇒ 用 ln2 + lnπ 组合）
void Log2PiMP(mpfr_ptr out)
{
    mpfr_t pi;
    mpfr_t two;
    mpfr_inits2(kP, pi, two, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_log(pi, pi, MPFR_RNDN);
    mpfr_const_log2(two, MPFR_RNDN);
    mpfr_add(out, pi, two, MPFR_RNDN);
    mpfr_clears(pi, two, nullptr);
}

/* ==========================================================================
 * 复数层（MPFR 4.2.2 无复数 API ⇒ 自建；只用实数 MPFR 原语）
 * ========================================================================== */

/// 复数（自研最小实现：只提供本参照需要的四则 / exp / log）
class CxRef {
public:
    CxRef()
    {
        mpfr_init2(re_, kP);
        mpfr_init2(im_, kP);
    }
    ~CxRef()
    {
        mpfr_clear(re_);
        mpfr_clear(im_);
    }
    CxRef(const CxRef&) = delete;
    CxRef& operator=(const CxRef&) = delete;
    mpfr_ptr Re() { return re_; }
    mpfr_ptr Im() { return im_; }
    mpfr_srcptr Re() const { return re_; }
    mpfr_srcptr Im() const { return im_; }

private:
    mpfr_t re_;
    mpfr_t im_;
};

/// 复数赋值
void CxRefSet(CxRef& dst, const CxRef& src)
{
    mpfr_set(dst.Re(), src.Re(), MPFR_RNDN);
    mpfr_set(dst.Im(), src.Im(), MPFR_RNDN);
}

/// 复数加法
void CxRefAdd(const CxRef& a, const CxRef& b, CxRef& r)
{
    mpfr_add(r.Re(), a.Re(), b.Re(), MPFR_RNDN);
    mpfr_add(r.Im(), a.Im(), b.Im(), MPFR_RNDN);
}

/// 复数减法
void CxRefSub(const CxRef& a, const CxRef& b, CxRef& r)
{
    mpfr_sub(r.Re(), a.Re(), b.Re(), MPFR_RNDN);
    mpfr_sub(r.Im(), a.Im(), b.Im(), MPFR_RNDN);
}

/// 复数乘法
/// @note **rev5 修正（别名安全）**：原实现先写 `r.Re()` 再读 `a.Re()` 算虚部；
///       当调用方传 `r == a`（如 `CxRefMul(invpow, tmp, invpow)`）时，虚部会用到
///       **已被覆写**的实部 ⇒ θ(t) 的 Stirling 递推被污染（实测偏差 4e−8…7e−7）。
///       现改为：先把四个乘积全部算进临时变量，再写回 r（允许 r 与 a/b 别名）。
void CxRefMul(const CxRef& a, const CxRef& b, CxRef& r)
{
    mpfr_t t1;
    mpfr_t t2;
    mpfr_t t3;
    mpfr_t t4;
    mpfr_inits2(kP, t1, t2, t3, t4, nullptr);
    mpfr_mul(t1, a.Re(), b.Re(), MPFR_RNDN);
    mpfr_mul(t2, a.Im(), b.Im(), MPFR_RNDN);
    mpfr_mul(t3, a.Re(), b.Im(), MPFR_RNDN);
    mpfr_mul(t4, a.Im(), b.Re(), MPFR_RNDN);
    mpfr_sub(r.Re(), t1, t2, MPFR_RNDN);
    mpfr_add(r.Im(), t3, t4, MPFR_RNDN);
    mpfr_clears(t1, t2, t3, t4, nullptr);
}

/// 复数除法
/// @note **rev5 修正（别名安全）**：同 `CxRefMul`，先算完再写回。
void CxRefDiv(const CxRef& a, const CxRef& b, CxRef& r)
{
    mpfr_t den;
    mpfr_t t1;
    mpfr_t t2;
    mpfr_t t3;
    mpfr_t t4;
    mpfr_inits2(kP, den, t1, t2, t3, t4, nullptr);
    mpfr_mul(den, b.Re(), b.Re(), MPFR_RNDN);
    mpfr_mul(t1, b.Im(), b.Im(), MPFR_RNDN);
    mpfr_add(den, den, t1, MPFR_RNDN);
    mpfr_mul(t1, a.Re(), b.Re(), MPFR_RNDN);
    mpfr_mul(t2, a.Im(), b.Im(), MPFR_RNDN);
    mpfr_add(t1, t1, t2, MPFR_RNDN);
    mpfr_mul(t3, a.Im(), b.Re(), MPFR_RNDN);
    mpfr_mul(t4, a.Re(), b.Im(), MPFR_RNDN);
    mpfr_sub(t3, t3, t4, MPFR_RNDN);
    mpfr_div(r.Re(), t1, den, MPFR_RNDN);
    mpfr_div(r.Im(), t3, den, MPFR_RNDN);
    mpfr_clears(den, t1, t2, t3, t4, nullptr);
}

/// 复数乘实数
void CxRefScale(mpfr_srcptr s, const CxRef& a, CxRef& r)
{
    mpfr_mul(r.Re(), s, a.Re(), MPFR_RNDN);
    mpfr_mul(r.Im(), s, a.Im(), MPFR_RNDN);
}

/// 复数主值对数
void CxRefLog(const CxRef& a, CxRef& r)
{
    mpfr_t m;
    mpfr_inits2(kP, m, nullptr);
    mpfr_hypot(m, a.Re(), a.Im(), MPFR_RNDN);
    mpfr_log(r.Re(), m, MPFR_RNDN);
    mpfr_atan2(r.Im(), a.Im(), a.Re(), MPFR_RNDN);
    mpfr_clears(m, nullptr);
}

/* ==========================================================================
 * MPFR Gauss–Legendre（节点 / 权重由 Newton 迭代在 MPFR 精度上求根）
 * ========================================================================== */

/// Gauss–Legendre 规则（节点与权重都在 MPFR 精度上算出）
class GLRule {
public:
    explicit GLRule(int n) : n_(n)
    {
        for (int i = 0; i < n_; ++i) {
            mpfr_init2(x_[i], kP);
            mpfr_init2(w_[i], kP);
        }
        Build();
    }
    ~GLRule()
    {
        for (int i = 0; i < n_; ++i) {
            mpfr_clear(x_[i]);
            mpfr_clear(w_[i]);
        }
    }
    GLRule(const GLRule&) = delete;
    GLRule& operator=(const GLRule&) = delete;
    /// 节点数
    int N() const { return n_; }
    /// 第 i 个节点
    mpfr_srcptr Node(int i) const { return x_[i]; }
    /// 第 i 个权重
    mpfr_srcptr Weight(int i) const { return w_[i]; }

private:
    /// Legendre 多项式 P_n(x) 与导数 P_n'(x)
    static void Legendre(int n, mpfr_srcptr x, mpfr_ptr p, mpfr_ptr dp);
    /// 用 Newton 迭代求根并算权重
    void Build();
    int n_;
    mpfr_t x_[64];
    mpfr_t w_[64];
};

void GLRule::Legendre(int n, mpfr_srcptr x, mpfr_ptr p, mpfr_ptr dp)
{
    mpfr_t pm1;
    mpfr_t pc;
    mpfr_t t1;
    mpfr_t t2;
    mpfr_inits2(kP, pm1, pc, t1, t2, nullptr);
    mpfr_set_ui(pm1, 1, MPFR_RNDN); /* P_0 */
    if (n == 0) {
        mpfr_set(p, pm1, MPFR_RNDN);
        mpfr_set_zero(dp, 1);
        mpfr_clears(pm1, pc, t1, t2, nullptr);
        return;
    }
    mpfr_set(pc, x, MPFR_RNDN); /* P_1 */
    for (int k = 2; k <= n; ++k) {
        mpfr_mul(t1, pc, x, MPFR_RNDN);
        mpfr_mul_ui(t1, t1, static_cast<unsigned long>(2 * k - 1), MPFR_RNDN);
        mpfr_mul_ui(t2, pm1, static_cast<unsigned long>(k - 1), MPFR_RNDN);
        mpfr_sub(t1, t1, t2, MPFR_RNDN);
        mpfr_div_ui(t1, t1, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_set(pm1, pc, MPFR_RNDN);
        mpfr_set(pc, t1, MPFR_RNDN);
    }
    mpfr_set(p, pc, MPFR_RNDN);
    /* P_n'(x) = n(x·P_n(x) − P_{n−1}(x))/(x²−1) */
    mpfr_mul(t1, x, pc, MPFR_RNDN);
    mpfr_sub(t1, t1, pm1, MPFR_RNDN);
    mpfr_mul_ui(t1, t1, static_cast<unsigned long>(n), MPFR_RNDN);
    mpfr_mul(t2, x, x, MPFR_RNDN);
    mpfr_sub_ui(t2, t2, 1, MPFR_RNDN);
    mpfr_div(dp, t1, t2, MPFR_RNDN);
    mpfr_clears(pm1, pc, t1, t2, nullptr);
}

void GLRule::Build()
{
    mpfr_t pi;
    mpfr_t x;
    mpfr_t p;
    mpfr_t dp;
    mpfr_t t1;
    mpfr_t t2;
    mpfr_inits2(kP, pi, x, p, dp, t1, t2, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    for (int i = 0; i < n_; ++i) {
        /* 初值：Chebyshev 型猜测 x_i = cos(π(2i+1)/(2n+1)) */
        mpfr_mul_ui(t1, pi, static_cast<unsigned long>(2 * i + 1), MPFR_RNDN);
        mpfr_div_ui(t1, t1, static_cast<unsigned long>(2 * n_ + 1), MPFR_RNDN);
        mpfr_cos(x, t1, MPFR_RNDN);
        for (int it = 0; it < 80; ++it) {
            Legendre(n_, x, p, dp);
            mpfr_div(t1, p, dp, MPFR_RNDN); /* P/P' */
            mpfr_sub(x, x, t1, MPFR_RNDN);
        }
        Legendre(n_, x, p, dp);
        /* 权重 w = 2/((1−x²)·P_n'(x)²) */
        mpfr_mul(t1, x, x, MPFR_RNDN);
        mpfr_ui_sub(t1, 1, t1, MPFR_RNDN);
        mpfr_mul(t2, dp, dp, MPFR_RNDN);
        mpfr_mul(t1, t1, t2, MPFR_RNDN);
        mpfr_ui_div(w_[i], 2, t1, MPFR_RNDN);
        mpfr_set(x_[i], x, MPFR_RNDN);
    }
    mpfr_clears(pi, x, p, dp, t1, t2, nullptr);
}

/// 在 [0,1] 上做 MPFR Gauss–Legendre 求积
/// @tparam F 被积函数（mpfr_srcptr u → mpfr_ptr 返回值）
template <typename F>
void GLIntegrate01(F f, mpfr_ptr out, const GLRule& rule)
{
    mpfr_t u;
    mpfr_t v;
    mpfr_t t1;
    mpfr_inits2(kP, u, v, t1, nullptr);
    mpfr_set_zero(out, 1);
    for (int i = 0; i < rule.N(); ++i) {
        /* 节点映射：x ∈ [−1,1] ⇒ u = (x+1)/2（Jacobian 1/2 在求和后统一乘） */
        mpfr_add_ui(t1, rule.Node(i), 1, MPFR_RNDN);
        mpfr_div_2ui(t1, t1, 1, MPFR_RNDN);
        mpfr_set(u, t1, MPFR_RNDN);
        f(u, v);
        mpfr_mul(v, v, rule.Weight(i), MPFR_RNDN);
        mpfr_add(out, out, v, MPFR_RNDN);
    }
    mpfr_div_2ui(out, out, 1, MPFR_RNDN); /* [0,1] 区间的 Jacobian 1/2 */
    mpfr_clears(u, v, t1, nullptr);
}

/// 在 [0,x] 上做 MPFR Gauss–Legendre 求积（把 [0,x] 映到 [0,1]）
/// @tparam F 被积函数（mpfr_srcptr t → mpfr_ptr 返回值）
template <typename F>
void GLIntegrate0X(F f, mpfr_ptr out, double x, const GLRule& rule)
{
    mpfr_t u;
    mpfr_t v;
    mpfr_t t1;
    mpfr_inits2(kP, u, v, t1, nullptr);
    mpfr_set_zero(out, 1);
    for (int i = 0; i < rule.N(); ++i) {
        /* 节点映射：ξ ∈ [−1,1] ⇒ u = (ξ+1)/2 ∈ [0,1] ⇒ t = x·u ∈ [0,x] */
        mpfr_add_ui(t1, rule.Node(i), 1, MPFR_RNDN);
        mpfr_div_2ui(t1, t1, 1, MPFR_RNDN);
        mpfr_set(u, t1, MPFR_RNDN);
        mpfr_mul_d(t1, u, x, MPFR_RNDN);
        f(t1, v);
        mpfr_mul(v, v, rule.Weight(i), MPFR_RNDN);
        mpfr_add(out, out, v, MPFR_RNDN);
    }
    mpfr_div_2ui(out, out, 1, MPFR_RNDN); /* [−1,1] → [0,1] 的 Jacobian 1/2 */
    mpfr_mul_d(out, out, x, MPFR_RNDN);   /* [0,1] → [0,x] */
    mpfr_clears(u, v, t1, nullptr);
}

/// 在 [a,b]（**MPFR 端点**）上做分段 Gauss–Legendre 求积
/// @tparam F 被积函数（mpfr_srcptr t → mpfr_ptr 返回值）
/// @param[in] f      被积函数
/// @param[out] out   积分值
/// @param[in] a      区间左端（MPFR）
/// @param[in] b      区间右端（MPFR）
/// @param[in] nSeg   段数
/// @param[in] rule   Gauss–Legendre 规则
/// @note **为什么段端点必须在 MPFR 里算**：端点若取 double 值，误差 u·|端点|
///       会经被积函数的相位（量级 ~x）放大 ⇒ 段内积分的**绝对**误差 ~u·x
///       （实测 x = 25 处 ~3e−15）⇒ 对 1e−40 级的参照口径**不可用**。
/// @note 段内映射：ξ ∈ [−1,1] ⇒ t = 中点 + 半宽·ξ；权重再乘半宽。
template <typename F>
void GLIntegrateSeg(F f, mpfr_ptr out, mpfr_srcptr a, mpfr_srcptr b, int nSeg, const GLRule& rule)
{
    mpfr_t w;
    mpfr_t cur;
    mpfr_t nxt;
    mpfr_t mid;
    mpfr_t half;
    mpfr_t t;
    mpfr_t v;
    mpfr_t seg;
    mpfr_t acc;
    mpfr_inits2(kP, w, cur, nxt, mid, half, t, v, seg, acc, nullptr);
    mpfr_sub(w, b, a, MPFR_RNDN);
    mpfr_div_ui(w, w, static_cast<unsigned long>(nSeg), MPFR_RNDN);
    mpfr_set(cur, a, MPFR_RNDN);
    mpfr_set_zero(acc, 1);
    for (int s = 0; s < nSeg; ++s) {
        mpfr_add(nxt, cur, w, MPFR_RNDN);
        mpfr_add(mid, cur, nxt, MPFR_RNDN);
        mpfr_div_2ui(mid, mid, 1, MPFR_RNDN);
        mpfr_sub(half, nxt, cur, MPFR_RNDN);
        mpfr_div_2ui(half, half, 1, MPFR_RNDN);
        mpfr_set_zero(seg, 1);
        for (int i = 0; i < rule.N(); ++i) {
            mpfr_mul(t, half, rule.Node(i), MPFR_RNDN);
            mpfr_add(t, t, mid, MPFR_RNDN);
            f(t, v);
            mpfr_mul(v, v, rule.Weight(i), MPFR_RNDN);
            mpfr_add(seg, seg, v, MPFR_RNDN);
        }
        /* 段的 Jacobian：映射 t = mid + half·ξ ⇒ 权重再乘 half（半宽） */
        mpfr_mul(seg, seg, half, MPFR_RNDN);
        mpfr_add(acc, acc, seg, MPFR_RNDN);
        mpfr_set(cur, nxt, MPFR_RNDN);
    }
    mpfr_set(out, acc, MPFR_RNDN);
    mpfr_clears(w, cur, nxt, mid, half, t, v, seg, acc, nullptr);
}

/* ==========================================================================
 * 级数核
 * ========================================================================== */
/// 0F1 级数：Σ q^k/((b)_k·k!)
void ZeroF1MP(mpfr_srcptr b, mpfr_srcptr q, mpfr_ptr out)
{
    mpfr_t term;
    mpfr_t tmp;
    mpfr_t den;
    mpfr_inits2(kP, term, tmp, den, nullptr);
    mpfr_set_ui(term, 1, MPFR_RNDN);
    mpfr_set_zero(out, 1);
    for (int k = 0; k < 60000; ++k) {
        mpfr_add(out, out, term, MPFR_RNDN);
        mpfr_mul(tmp, term, q, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, static_cast<unsigned long>(k + 1), MPFR_RNDN);
        mpfr_add_ui(den, b, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_div(tmp, tmp, den, MPFR_RNDN);
        mpfr_set(term, tmp, MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(out) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_clears(term, tmp, den, nullptr);
}

/// 1F1 级数：Σ (a)_k/(b)_k · x^k/k!
/// @note **rev8 判据侧修正**：收敛判据改以 **Σ|项|** 为尺度（`SeriesNegligible`），
///       而非「和」—— 1F1(1;2;−2) 的前两项恰为 1 与 −1 ⇒ 部分和**恰为 0**
///       ⇒ 旧判据踩上 `mpfr_get_exp(0)` 的 LONG_MIN 溢出 ⇒ 恒真 ⇒ 首轮即截断
///       ⇒ 参照返回 0 而非真值 0.43233235838169365。
void Hyp1F1Series(mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr x, mpfr_ptr out)
{
    mpfr_t term;
    mpfr_t tmp;
    mpfr_t den1;
    mpfr_t den2;
    mpfr_t absSum;
    mpfr_t atmp;
    mpfr_inits2(kP, term, tmp, den1, den2, absSum, atmp, nullptr);
    mpfr_set_ui(term, 1, MPFR_RNDN);
    mpfr_set_zero(out, 1);
    mpfr_set_zero(absSum, 1);
    for (int k = 0; k < 400000; ++k) {
        mpfr_add(out, out, term, MPFR_RNDN);
        mpfr_abs(atmp, term, MPFR_RNDN);
        mpfr_add(absSum, absSum, atmp, MPFR_RNDN);
        mpfr_mul(tmp, term, x, MPFR_RNDN);
        mpfr_add_ui(den1, a, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_mul(tmp, tmp, den1, MPFR_RNDN);
        mpfr_add_ui(den2, b, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_div(tmp, tmp, den2, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, static_cast<unsigned long>(k + 1), MPFR_RNDN);
        mpfr_set(term, tmp, MPFR_RNDN);
        if (SeriesNegligible(term, absSum)) {
            break;
        }
    }
    mpfr_clears(term, tmp, den1, den2, absSum, atmp, nullptr);
}

/// 2F1 级数：Σ (a)_k (b)_k/((c)_k·k!) · x^k
void Hyp2F1Series(mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr c, mpfr_srcptr x, mpfr_ptr out)
{
    mpfr_t term;
    mpfr_t tmp;
    mpfr_t f1;
    mpfr_t f2;
    mpfr_t den;
    mpfr_t absSum;
    mpfr_t atmp;
    mpfr_inits2(kP, term, tmp, f1, f2, den, absSum, atmp, nullptr);
    mpfr_set_ui(term, 1, MPFR_RNDN);
    mpfr_set_zero(out, 1);
    mpfr_set_zero(absSum, 1);
    for (int k = 0; k < 400000; ++k) {
        mpfr_add(out, out, term, MPFR_RNDN);
        mpfr_abs(atmp, term, MPFR_RNDN);
        mpfr_add(absSum, absSum, atmp, MPFR_RNDN);
        mpfr_mul(tmp, term, x, MPFR_RNDN);
        mpfr_add_ui(f1, a, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_mul(tmp, tmp, f1, MPFR_RNDN);
        mpfr_add_ui(f2, b, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_mul(tmp, tmp, f2, MPFR_RNDN);
        mpfr_add_ui(den, c, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_div(tmp, tmp, den, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, static_cast<unsigned long>(k + 1), MPFR_RNDN);
        mpfr_set(term, tmp, MPFR_RNDN);
        if (SeriesNegligible(term, absSum)) {
            break;
        }
    }
    mpfr_clears(term, tmp, f1, f2, den, absSum, atmp, nullptr);
}

/// 2F2 级数：Σ (a)_k (b)_k/((c)_k (d)_k) · x^k/k!
void Hyp2F2Series(mpfr_srcptr a, mpfr_srcptr b, mpfr_srcptr c, mpfr_srcptr d, mpfr_srcptr x,
                   mpfr_ptr out)
{
    mpfr_t term;
    mpfr_t tmp;
    mpfr_t f1;
    mpfr_t f2;
    mpfr_t den1;
    mpfr_t den2;
    mpfr_t absSum;
    mpfr_t atmp;
    mpfr_inits2(kP, term, tmp, f1, f2, den1, den2, absSum, atmp, nullptr);
    mpfr_set_ui(term, 1, MPFR_RNDN);
    mpfr_set_zero(out, 1);
    mpfr_set_zero(absSum, 1);
    for (int k = 0; k < 400000; ++k) {
        mpfr_add(out, out, term, MPFR_RNDN);
        mpfr_abs(atmp, term, MPFR_RNDN);
        mpfr_add(absSum, absSum, atmp, MPFR_RNDN);
        mpfr_mul(tmp, term, x, MPFR_RNDN);
        mpfr_add_ui(f1, a, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_mul(tmp, tmp, f1, MPFR_RNDN);
        mpfr_add_ui(f2, b, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_mul(tmp, tmp, f2, MPFR_RNDN);
        mpfr_add_ui(den1, c, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_div(tmp, tmp, den1, MPFR_RNDN);
        mpfr_add_ui(den2, d, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_div(tmp, tmp, den2, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, static_cast<unsigned long>(k + 1), MPFR_RNDN);
        mpfr_set(term, tmp, MPFR_RNDN);
        if (SeriesNegligible(term, absSum)) {
            break;
        }
    }
    mpfr_clears(term, tmp, f1, f2, den1, den2, absSum, atmp, nullptr);
}

/* ==========================================================================
 * Bessel 参照
 * ========================================================================== */

/// Bessel J_ν(x) 的**级数路径**（一般阶；自检时用于与 mpfr_jn 对账）
void JSeriesMP(mpfr_ptr out, double nu, double x)
{
    /* J_ν(x) = (x/2)^ν/Γ(ν+1)·0F1(ν+1; −x²/4) */
    mpfr_t halfx;
    mpfr_t pref;
    mpfr_t gam;
    mpfr_t bpar;
    mpfr_t q;
    mpfr_t sum;
    mpfr_t nuv;
    mpfr_inits2(kP, halfx, pref, gam, bpar, q, sum, nuv, nullptr);
    mpfr_set_d(halfx, x, MPFR_RNDN);
    mpfr_mul_d(halfx, halfx, 0.5, MPFR_RNDN);
    mpfr_set_d(nuv, nu, MPFR_RNDN);
    mpfr_pow(pref, halfx, nuv, MPFR_RNDN);
    mpfr_set(bpar, nuv, MPFR_RNDN);
    mpfr_add_ui(bpar, bpar, 1, MPFR_RNDN); /* b = ν+1 */
    mpfr_set(gam, bpar, MPFR_RNDN);
    mpfr_gamma(gam, gam, MPFR_RNDN); /* Γ(ν+1) */
    mpfr_mul(q, halfx, halfx, MPFR_RNDN);
    mpfr_neg(q, q, MPFR_RNDN);
    ZeroF1MP(bpar, q, sum);
    mpfr_mul(pref, pref, sum, MPFR_RNDN);
    mpfr_div(out, pref, gam, MPFR_RNDN);
    mpfr_clears(halfx, pref, gam, bpar, q, sum, nuv, nullptr);
}

/// Bessel J_ν(x)（整数阶走 mpfr_jn；一般阶走 0F1 级数）
void JMP(mpfr_ptr out, double nu, double x)
{
    if (IsInt(nu) && (std::fabs(nu) < 1.0e6)) {
        const long n = static_cast<long>(std::floor(nu + 0.5));
        mpfr_t arg;
        mpfr_init2(arg, kP);
        mpfr_set_d(arg, x, MPFR_RNDN);
        if (n >= 0) {
            mpfr_jn(out, static_cast<long>(n), arg, MPFR_RNDN);
        } else {
            /* J_{−m} = (−1)^m J_m */
            mpfr_t t;
            mpfr_init2(t, kP);
            mpfr_jn(t, static_cast<long>(-n), arg, MPFR_RNDN);
            if (((-n) % 2) != 0) {
                mpfr_neg(t, t, MPFR_RNDN);
            }
            mpfr_set(out, t, MPFR_RNDN);
            mpfr_clear(t);
        }
        mpfr_clear(arg);
        return;
    }
    JSeriesMP(out, nu, x);
}

/// Bessel I_ν(x)（0F1 级数；各项同号 ⇒ 无相消）
/// @note **rev10（判据侧缺陷修复）：负整阶的保护**。0F1 级数在 `b = ν+1` 为
///       **非正整数**时**有极点**（`b = 0, −1, −2, …` ⇒ `(b)_k` 含零因子 ⇒ 级数
///       发散）⇒ 旧路径对 ν = −1、−2、… 给出 **0 或 NaN**（实测 ν=−1 ⇒ 0、
///       ν=−2 ⇒ NaN），而**被测侧是对的**（L7 贝塞尔组员上报；被测侧对负整阶
///       走 `nuEff = |ν|` ⇒ `I_{−n} = I_n`）。
///       **修法**：对**负整阶**用恒等式 **I_{−n}(x) = I_n(x)**（n ∈ ℕ）⇒ 改取
///       `|ν|` 的级数（此时 `b = |ν|+1` 是正整数 ⇒ 无极点）。
///       ⚠ 该恒等式**只对整阶成立**（一般 ν 的 `I_{−ν} ≠ I_ν`，真关系是
///       `I_{−ν} − I_ν = (2/π)·sin(πν)·K_ν`）⇒ 分派条件是「**负**且**是整数**」，
///       **不是**「ν < 0」。
/// @note **与被测侧的关系**：被测侧对**负的非整数阶**走"反射 + K"（`BesselI.cpp`
///       rev6/rev7），本参照对**一般阶**同样走 0F1 级数 ⇒ 两条路径**算法不同**
///       （级数 vs 反射+K）⇒ 仍是独立对账；**负整阶**是唯一共用「取 |ν|」这一
///       恒等式的分支 ⇒ 该点的对账价值由**积分表示**（自检第 ⑩ 项）承担。
void IMP(mpfr_ptr out, double nu, double x)
{
    if (IsInt(nu) && (nu < 0.0) && (std::fabs(nu) < 1.0e6)) {
        nu = -nu; /* I_{−n}(x) = I_n(x) */
    }
    /* I_ν(x) = (x/2)^ν/Γ(ν+1)·0F1(ν+1; +x²/4) */
    mpfr_t halfx;
    mpfr_t pref;
    mpfr_t gam;
    mpfr_t bpar;
    mpfr_t q;
    mpfr_t sum;
    mpfr_t nuv;
    mpfr_inits2(kP, halfx, pref, gam, bpar, q, sum, nuv, nullptr);
    mpfr_set_d(halfx, x, MPFR_RNDN);
    mpfr_mul_d(halfx, halfx, 0.5, MPFR_RNDN);
    mpfr_set_d(nuv, nu, MPFR_RNDN);
    mpfr_pow(pref, halfx, nuv, MPFR_RNDN);
    mpfr_set(bpar, nuv, MPFR_RNDN);
    mpfr_add_ui(bpar, bpar, 1, MPFR_RNDN); /* b = ν+1 */
    mpfr_set(gam, bpar, MPFR_RNDN);
    mpfr_gamma(gam, gam, MPFR_RNDN); /* Γ(ν+1) */
    mpfr_mul(q, halfx, halfx, MPFR_RNDN);
    ZeroF1MP(bpar, q, sum);
    mpfr_mul(pref, pref, sum, MPFR_RNDN);
    mpfr_div(out, pref, gam, MPFR_RNDN);
    mpfr_clears(halfx, pref, gam, bpar, q, sum, nuv, nullptr);
}

/// Gauss–Legendre 规则（64 节点；进程内缓存；定义见 Carlson 段）
const GLRule& CarlsonRule();

/// Schläfli 第二积分的截断点（定义见 Y 段）
double YSchlaefliTMax(double nu, double x);

/// Y_ν(x) 的**整数阶路径**：MPFR 内建 `mpfr_yn`（负整阶用 Y_{−n} = (−1)^n·Y_n）
/// @note **与被测侧不同源**：被测侧整数阶走**ν-正则级数**（DD，`BesselYRegularDd`）
///       ⇒ 本路径是 MPFR 自带的独立实现 ⇒ 公式级错误不会两边同时犯。
void YMPInt(mpfr_ptr out, double nu, double x)
{
    const long n = static_cast<long>(std::floor(nu + 0.5));
    mpfr_t arg;
    mpfr_init2(arg, kP);
    mpfr_set_d(arg, x, MPFR_RNDN);
    if (n >= 0) {
        mpfr_yn(out, static_cast<long>(n), arg, MPFR_RNDN);
    } else {
        mpfr_t t;
        mpfr_init2(t, kP);
        mpfr_yn(t, static_cast<long>(-n), arg, MPFR_RNDN);
        if (((-n) % 2) != 0) {
            mpfr_neg(t, t, MPFR_RNDN);
        }
        mpfr_set(out, t, MPFR_RNDN);
        mpfr_clear(t);
    }
    mpfr_clear(arg);
}

/// Y_ν(x) 的**反射路径**（一般阶）：Y_ν = (cos(πν)·J_ν(x) − J_{−ν}(x))/sin(πν)
/// @note **本路径与被测侧同公式** ⇒ **只在中 x 区（3 < x < 60）使用**：被测侧在
///       该区走 Schläfli 积分 ⇒ 公式互异（21 篇 §4.1）。
void YMPReflect(mpfr_ptr out, double nu, double x)
{
    mpfr_t piv;
    mpfr_t sn;
    mpfr_t cs;
    mpfr_t jpos;
    mpfr_t jneg;
    mpfr_inits2(kP, piv, sn, cs, jpos, jneg, nullptr);
    mpfr_const_pi(piv, MPFR_RNDN);
    mpfr_mul_d(piv, piv, nu, MPFR_RNDN);
    mpfr_sin(sn, piv, MPFR_RNDN);
    mpfr_cos(cs, piv, MPFR_RNDN);
    JMP(jpos, nu, x);
    JMP(jneg, -nu, x);
    mpfr_mul(cs, cs, jpos, MPFR_RNDN);
    mpfr_sub(cs, cs, jneg, MPFR_RNDN);
    mpfr_div(out, cs, sn, MPFR_RNDN);
    mpfr_clears(piv, sn, cs, jpos, jneg, nullptr);
}

/// Y 的 **Schläfli 积分路径**（DLMF 10.9.5 的积分表示）
/// @note **与被测侧不同源**：被测侧在 x ≤ 3（或 x ≤ |ν|）走**反射式** ⇒ 本路径
///       在该区与被测**公式互异**。
/// @note **为什么积分路径能在小 x 上用**：被积函数在 t 上**解析**（sinh / exp 都是
///       整函数）⇒ 只需把区间分段（段端点在 MPFR 里算 ⇒ 端点误差 ~1e−60），
///       段内用 Gauss–Legendre ⇒ 误差由段的解析半径决定 ⇒ 可到 1e−40 量级。
/// @note **截断点取 "x·sinh(t) − |ν|·t = 90"**：该点处被积函数已衰减到 e^{−90}
///       ⇒ 尾巴可忽略（e^{−90} ≈ 1.2e−39）。
void YSchlaefliMP(mpfr_ptr out, double nu, double x)
{
    const GLRule& rule = CarlsonRule();
    mpfr_t pi;
    mpfr_t zero;
    mpfr_t nuM;
    mpfr_t xM;
    mpfr_t cosPiNu;
    mpfr_t i1;
    mpfr_t i2;
    mpfr_t tmp;
    mpfr_t sum;
    mpfr_inits2(kP, pi, zero, nuM, xM, cosPiNu, i1, i2, tmp, sum, nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_zero(zero, 1);
    mpfr_set_d(nuM, nu, MPFR_RNDN);
    mpfr_set_d(xM, x, MPFR_RNDN);
    {
        mpfr_t piv;
        mpfr_init2(piv, kP);
        mpfr_const_pi(piv, MPFR_RNDN);
        mpfr_mul_d(piv, piv, nu, MPFR_RNDN);
        mpfr_cos(cosPiNu, piv, MPFR_RNDN);
        mpfr_clear(piv);
    }
    /* 第一积分：I1 = ∫_0^π sin(x·sinτ − ν·τ) dτ
     * 段数按"相位总推进量 (2x + |ν|π) / 段数 ≲ 2 弧度"取 ⇒ 段内 GL 收敛到机器精度。*/
    const int nSeg1 = static_cast<int>(x + std::fabs(nu)) + 2;
    GLIntegrateSeg(
        [&](mpfr_srcptr tau, mpfr_ptr o) {
            mpfr_t sh;
            mpfr_init2(sh, kP);
            mpfr_sin(sh, tau, MPFR_RNDN);
            mpfr_mul(o, xM, sh, MPFR_RNDN);
            mpfr_mul(sh, nuM, tau, MPFR_RNDN);
            mpfr_sub(o, o, sh, MPFR_RNDN);
            mpfr_sin(o, o, MPFR_RNDN);
            mpfr_clear(sh);
        },
        i1, zero, pi, nSeg1, rule);
    /* 第二积分：I2 = ∫_0^{t_max} [e^{νt} + cos(πν)·e^{−νt}]·e^{−x·sinh t} dt */
    const double tMax = YSchlaefliTMax(nu, x);
    {
        mpfr_t tMaxM;
        mpfr_init2(tMaxM, kP);
        mpfr_set_d(tMaxM, tMax, MPFR_RNDN);
        const int nSeg2 = static_cast<int>(tMax * 2.0) + 4;
        GLIntegrateSeg(
            [&](mpfr_srcptr t, mpfr_ptr o) {
                mpfr_t sh;
                mpfr_t e1;
                mpfr_t e2;
                mpfr_t ex;
                mpfr_inits2(kP, sh, e1, e2, ex, nullptr);
                mpfr_sinh(sh, t, MPFR_RNDN);
                mpfr_mul(ex, xM, sh, MPFR_RNDN);
                mpfr_neg(ex, ex, MPFR_RNDN);
                mpfr_exp(ex, ex, MPFR_RNDN); /* e^{−x·sinh t} */
                mpfr_mul(e1, nuM, t, MPFR_RNDN);
                mpfr_exp(e1, e1, MPFR_RNDN); /* e^{νt} */
                mpfr_mul(e2, nuM, t, MPFR_RNDN);
                mpfr_neg(e2, e2, MPFR_RNDN);
                mpfr_exp(e2, e2, MPFR_RNDN); /* e^{−νt} */
                mpfr_mul(e2, e2, cosPiNu, MPFR_RNDN);
                mpfr_add(e1, e1, e2, MPFR_RNDN);
                mpfr_mul(o, e1, ex, MPFR_RNDN);
                mpfr_clears(sh, e1, e2, ex, nullptr);
            },
            i2, zero, tMaxM, nSeg2, rule);
        mpfr_clear(tMaxM);
    }
    /* Y = I1/π − I2/π */
    mpfr_div(tmp, i1, pi, MPFR_RNDN);
    mpfr_div(sum, i2, pi, MPFR_RNDN);
    mpfr_sub(out, tmp, sum, MPFR_RNDN);
    mpfr_clears(pi, zero, nuM, xM, cosPiNu, i1, i2, tmp, sum, nullptr);
}

/// Schläfli 第二积分的截断点：解 x·sinh(t) − |ν|·t = 90（不动点迭代）
/// @note **为什么用不动点迭代**：方程左端含 sinh ⇒ 直接求根需 bracket；
///       t = asinh((90 + |ν|·t)/x) 的映射在 t > 0 上是压缩的（导数 ~ |ν|/(x·cosh t)）
///       ⇒ 迭代 60 次即收敛到 double 精度。
double YSchlaefliTMax(double nu, double x)
{
    const double a = std::fabs(nu);
    double t = std::asinh(90.0 / x);
    for (int i = 0; i < 60; ++i) {
        const double nt = std::asinh((90.0 + (a * t)) / x);
        const bool done = std::fabs(nt - t) <= (1.0e-13 * (1.0 + t));
        t = nt;
        if (done) {
            break;
        }
    }
    return t;
}

/// Y_ν(x) 的 **Hankel 渐近路径**（DLMF 10.17 的渐近展开）
/// @note **与被测侧不同源**：被测侧在大 x 走 Schläfli 积分 ⇒ 本路径公式互异。
/// @note **公式**：H_ν^(1)(x) ~ √(2/(πx))·e^{iω}·Σ_k i^k·a_k(ν)/x^k，
///       ω = x − νπ/2 − π/4，a_k(ν) = Π_{m=1}^{k}(4ν² − (2m−1)²)/(k!·8^k)；
///       Y_ν = Im H_ν^(1) ⇒ Y_ν ~ √(2/(πx))·(sin ω·P + cos ω·Q)，
///       P = Σ_j (−1)^j·a_{2j}/x^{2j}，Q = Σ_j (−1)^j·a_{2j+1}/x^{2j+1}。
/// @note **截断**：渐近级数发散 ⇒ 在**最小项**处截断（末项 ~ e^{−2x}·√(4πx)）
///       ⇒ x ≥ 60 时末项 ≲ 2e−51（相对误差 ≲ 1e−49）。
void YHankelAsymMP(mpfr_ptr out, double nu, double x)
{
    mpfr_t pi;
    mpfr_t nuM;
    mpfr_t xM;
    mpfr_t nu4;
    mpfr_t ak;
    mpfr_t akPrev;
    mpfr_t term;
    mpfr_t termPrev;
    mpfr_t xk;
    mpfr_t p;
    mpfr_t q;
    mpfr_t omega;
    mpfr_t sn;
    mpfr_t cs;
    mpfr_t norm;
    mpfr_t tmp;
    mpfr_inits2(kP, pi, nuM, xM, nu4, ak, akPrev, term, termPrev, xk, p, q, omega, sn, cs, norm, tmp,
                nullptr);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_set_d(nuM, nu, MPFR_RNDN);
    mpfr_set_d(xM, x, MPFR_RNDN);
    mpfr_mul(nu4, nuM, nuM, MPFR_RNDN);
    mpfr_mul_ui(nu4, nu4, 4, MPFR_RNDN); /* 4ν² */
    /* ω = x − νπ/2 − π/4 */
    mpfr_set(omega, xM, MPFR_RNDN);
    mpfr_mul(tmp, pi, nuM, MPFR_RNDN);
    mpfr_div_2ui(tmp, tmp, 1, MPFR_RNDN);
    mpfr_sub(omega, omega, tmp, MPFR_RNDN);
    mpfr_div_ui(tmp, pi, 4, MPFR_RNDN);
    mpfr_sub(omega, omega, tmp, MPFR_RNDN);
    mpfr_sin(sn, omega, MPFR_RNDN);
    mpfr_cos(cs, omega, MPFR_RNDN);
    /* 级数：逐项累加，在最小项处截断 */
    /* 累加器 p / q **必须显式清零**：MPFR 4.x 的 `mpfr_init2`/`mpfr_inits2`
     * 把变量初始化为 **NaN**（不是 0）⇒ 旧代码靠 `mpfr_inits2` 的隐式清零
     * ⇒ p、q 从第一项起就是 NaN ⇒ **整条渐近路径返回 NaN**
     * （实测：ν = 0/±1e−3/±0.1/±0.7 × x = 60/100/1000 全部 NaN；
     *  该缺陷此前不可见，因为自检用 `fmax` 聚合而 **`fmax` 会吞掉 NaN**
     *  ⇒ 自检第 ⑪–⑫ 项对 NaN 完全无感 ⇒ 见 `RelDiffMP` 的 NaN 守卫）。 */
    mpfr_set_zero(p, 1);
    mpfr_set_zero(q, 1);
    mpfr_set_ui(ak, 1, MPFR_RNDN);
    mpfr_set_ui(xk, 1, MPFR_RNDN);
    mpfr_set_zero(termPrev, 1);
    for (int k = 0; k < 4000; ++k) {
        mpfr_div(term, ak, xk, MPFR_RNDN);
        if ((k > 0) && (mpfr_cmpabs(term, termPrev) > 0)) {
            break; /* 已过最小项 ⇒ 截断（末项 ~ e^{−2x}） */
        }
        if ((k % 2) == 0) {
            if (((k / 2) % 2) == 0) {
                mpfr_add(p, p, term, MPFR_RNDN);
            } else {
                mpfr_sub(p, p, term, MPFR_RNDN);
            }
        } else {
            if ((((k - 1) / 2) % 2) == 0) {
                mpfr_add(q, q, term, MPFR_RNDN);
            } else {
                mpfr_sub(q, q, term, MPFR_RNDN);
            }
        }
        mpfr_set(termPrev, term, MPFR_RNDN);
        /* a_{k+1} = a_k·(4ν² − (2k+1)²)/(8(k+1)) */
        mpfr_set_ui(tmp, static_cast<unsigned long>(2 * k + 1), MPFR_RNDN);
        mpfr_mul_ui(tmp, tmp, static_cast<unsigned long>(2 * k + 1), MPFR_RNDN);
        mpfr_sub(tmp, nu4, tmp, MPFR_RNDN);
        mpfr_mul(ak, ak, tmp, MPFR_RNDN);
        mpfr_div_ui(ak, ak, static_cast<unsigned long>(8 * (k + 1)), MPFR_RNDN);
        mpfr_mul(xk, xk, xM, MPFR_RNDN);
    }
    /* √(2/(πx))·(sin ω·P + cos ω·Q) */
    mpfr_ui_div(norm, 2, pi, MPFR_RNDN);
    mpfr_div(norm, norm, xM, MPFR_RNDN);
    mpfr_sqrt(norm, norm, MPFR_RNDN);
    mpfr_mul(tmp, sn, p, MPFR_RNDN);
    mpfr_mul(akPrev, cs, q, MPFR_RNDN);
    mpfr_add(tmp, tmp, akPrev, MPFR_RNDN);
    mpfr_mul(out, norm, tmp, MPFR_RNDN);
    mpfr_clears(pi, nuM, xM, nu4, ak, akPrev, term, termPrev, xk, p, q, omega, sn, cs, norm, tmp,
                nullptr);
}

/// Bessel Y_ν(x)（**按区域分派**到公式互异的路径；见盒式头的 R-BesselY-分派）
/// @note **分派表**（被测侧路径见 `src/Special/Bessel/BesselY.cpp` 的盒式头）：
///   - 整数阶 ⇒ `mpfr_yn`（被测：ν-正则级数 ⇒ 公式互异）；
///   - x ≤ 3 或 x ≤ |ν| ⇒ Schläfli 积分（被测：反射式 ⇒ 公式互异）；
///   - 3 < x < 60 ⇒ 反射式（被测：Schläfli 积分 ⇒ 公式互异）；
///   - x ≥ 60 ⇒ Hankel 渐近（被测：Schläfli 积分 ⇒ 公式互异）。
void YMP(mpfr_ptr out, double nu, double x)
{
    if (IsInt(nu) && (std::fabs(nu) < 1.0e6)) {
        YMPInt(out, nu, x);
        return;
    }
    if ((x <= kYIntegralLimit) || (x <= std::fabs(nu))) {
        YSchlaefliMP(out, nu, x);
        return;
    }
    if (x >= kYAsymLimit) {
        YHankelAsymMP(out, nu, x);
        return;
    }
    YMPReflect(out, nu, x);
}

/// Bessel K_ν(x)（整数阶：调和数级数；一般阶：反射恒等式）
void KMP(mpfr_ptr out, double nu, double x)
{
    if (!(IsInt(nu) && (std::fabs(nu) < 1.0e4))) {
        /* K_ν(x) = (π/2)·(I_{−ν}(x) − I_ν(x))/sin(πν) */
        mpfr_t piv;
        mpfr_t ip;
        mpfr_t im;
        mpfr_t sn;
        mpfr_t halfPi;
        mpfr_inits2(kP, piv, ip, im, sn, halfPi, nullptr);
        mpfr_const_pi(piv, MPFR_RNDN);
        IMP(ip, nu, x);
        IMP(im, -nu, x);
        mpfr_sub(ip, im, ip, MPFR_RNDN);
        mpfr_mul(piv, piv, ip, MPFR_RNDN);
        mpfr_div_2ui(halfPi, piv, 1, MPFR_RNDN);
        mpfr_const_pi(piv, MPFR_RNDN);
        mpfr_mul_d(piv, piv, nu, MPFR_RNDN);
        mpfr_sin(sn, piv, MPFR_RNDN);
        mpfr_div(out, halfPi, sn, MPFR_RNDN);
        mpfr_clears(piv, ip, im, sn, halfPi, nullptr);
        return;
    }
    const long n = static_cast<long>(std::floor(nu + 0.5));
    const long nabs = (n < 0) ? -n : n;
    mpfr_t xm;
    mpfr_t q4;
    mpfr_t i0;
    mpfr_t i1;
    mpfr_t sumHK;
    mpfr_t sumKH;
    mpfr_t harm;
    mpfr_t euler;
    mpfr_t logHalfX;
    mpfr_t kprev;
    mpfr_t kcurr;
    mpfr_t tmp;
    mpfr_inits2(kP, xm, q4, i0, i1, sumHK, sumKH, harm, euler, logHalfX, kprev, kcurr, tmp,
                nullptr);
    mpfr_set_d(xm, x, MPFR_RNDN);
    mpfr_mul(q4, xm, xm, MPFR_RNDN);
    mpfr_div_2ui(q4, q4, 2, MPFR_RNDN); /* q = x²/4 */
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_div_ui(logHalfX, xm, 2, MPFR_RNDN);
    mpfr_log(logHalfX, logHalfX, MPFR_RNDN); /* ln(x/2) */
    /* i0 = Σ t_k；i1 = Σ t_k/(k+1)；sumHK = Σ_{k≥1} H_k t_k；sumKH = Σ_{k≥1} k H_k t_k */
    mpfr_set_ui(tmp, 1, MPFR_RNDN);
    ZeroF1MP(tmp, q4, i0);
    mpfr_set_ui(tmp, 2, MPFR_RNDN);
    ZeroF1MP(tmp, q4, i1);
    mpfr_set_zero(sumHK, 1);
    mpfr_set_zero(sumKH, 1);
    {
        mpfr_t term;
        mpfr_t tmp2;
        mpfr_inits2(kP, term, tmp2, nullptr);
        mpfr_set_ui(term, 1, MPFR_RNDN); /* t_0 */
        mpfr_set_zero(harm, 1);          /* H_0 = 0 */
        for (int k = 1; k < 60000; ++k) {
            /* H_k = H_{k−1} + 1/k */
            mpfr_set_ui(tmp, 1, MPFR_RNDN);
            mpfr_set_ui(tmp2, static_cast<unsigned long>(k), MPFR_RNDN);
            mpfr_ui_div(tmp, 1, tmp2, MPFR_RNDN);
            mpfr_add(harm, harm, tmp, MPFR_RNDN);
            /* t_k = t_{k−1}·q/k² */
            mpfr_mul(term, term, q4, MPFR_RNDN);
            mpfr_div_ui(term, term, static_cast<unsigned long>(k), MPFR_RNDN);
            mpfr_div_ui(term, term, static_cast<unsigned long>(k), MPFR_RNDN);
            mpfr_mul(tmp, term, harm, MPFR_RNDN);
            mpfr_add(sumHK, sumHK, tmp, MPFR_RNDN);
            mpfr_mul_ui(tmp, tmp, static_cast<unsigned long>(k), MPFR_RNDN);
            mpfr_add(sumKH, sumKH, tmp, MPFR_RNDN);
            if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(i0) - kSeriesExpGap))) {
                break;
            }
        }
        mpfr_clears(term, tmp2, nullptr);
    }
    /* I_1 = (x/2)·Σ t_k/(k+1) */
    mpfr_div_ui(tmp, xm, 2, MPFR_RNDN);
    mpfr_mul(i1, i1, tmp, MPFR_RNDN);
    /* K_0 = −(ln(x/2)+γ)·I_0 + Σ H_k t_k */
    mpfr_add(tmp, logHalfX, euler, MPFR_RNDN);
    mpfr_neg(tmp, tmp, MPFR_RNDN);
    mpfr_mul(tmp, tmp, i0, MPFR_RNDN);
    mpfr_add(kprev, tmp, sumHK, MPFR_RNDN);
    if (nabs == 0) {
        mpfr_set(out, kprev, MPFR_RNDN);
        mpfr_clears(xm, q4, i0, i1, sumHK, sumKH, harm, euler, logHalfX, kprev, kcurr, tmp,
                    nullptr);
        return;
    }
    /* K_1 = I_0/x + (ln(x/2)+γ)·I_1 − (2/x)·Σ k H_k t_k
       **rev5 修**：原实现写的是 `− (Σ k H_k t_k)/(2x)`（把因子 2 写成了 1/2）
       ⇒ K_1 偏大（实测 BesselKRef(1.0, 1.0) = 1.0508864022278155，而真值
       K_1(1) = 0.6019072301972346；1.0508864022278155 恰是 **K_2(1)**）
       ⇒ 整数阶的递推 K_{m+1} = K_{m−1} + (2m/x)·K_m 把这个错值一路放大
       ⇒ 参照侧 Bessel K 全族失效。
       推导：K_1 = −dK_0/dx，K_0 = −(ln(x/2)+γ)I_0 + Σ H_k t_k，
       d/dx[Σ H_k t_k] = (2/x)·Σ k H_k t_k（t_k = (x²/4)^k/(k!)² ⇒ dt_k/dx = 2k t_k/x）。 */
    mpfr_div(tmp, i0, xm, MPFR_RNDN);
    mpfr_add(kcurr, logHalfX, euler, MPFR_RNDN);
    mpfr_mul(kcurr, kcurr, i1, MPFR_RNDN);
    mpfr_add(kcurr, kcurr, tmp, MPFR_RNDN);
    mpfr_mul_ui(tmp, sumKH, 2, MPFR_RNDN);
    mpfr_div(tmp, tmp, xm, MPFR_RNDN);
    mpfr_sub(kcurr, kcurr, tmp, MPFR_RNDN);
    for (long m = 1; m < nabs; ++m) {
        /* K_{m+1} = K_{m−1} + (2m/x)·K_m */
        mpfr_mul_ui(tmp, kcurr, static_cast<unsigned long>(2 * m), MPFR_RNDN);
        mpfr_div(tmp, tmp, xm, MPFR_RNDN);
        mpfr_add(tmp, tmp, kprev, MPFR_RNDN);
        mpfr_set(kprev, kcurr, MPFR_RNDN);
        mpfr_set(kcurr, tmp, MPFR_RNDN);
    }
    mpfr_set(out, kcurr, MPFR_RNDN);
    mpfr_clears(xm, q4, i0, i1, sumHK, sumKH, harm, euler, logHalfX, kprev, kcurr, tmp,
                nullptr);
}

/* ==========================================================================
 * ζ / η / Riemann–Siegel Z 参照
 * ========================================================================== */

/// ζ(s)（实 s）：MPFR 内建
void ZetaRealMP(mpfr_ptr out, double s)
{
    mpfr_t t;
    mpfr_init2(t, kP);
    mpfr_set_d(t, s, MPFR_RNDN);
    mpfr_zeta(out, t, MPFR_RNDN);
    mpfr_clear(t);
}

/// ζ(s)（复 s = σ+it，σ > 0）：**Euler 变换的交错级数**
///   η(s) = Σ_{n≥0} (−1)^n (n+1)^{−s} = Σ_{k≥0} Δ^k a_0 / 2^{k+1}，a_n = (n+1)^{−s}
///   ζ(s) = η(s)/(1 − 2^{1−s})
/// **约定（rev4 登记）**：本函数产出 **ζ(σ + it)** 本身（虚部为 +t），不是共轭；
///   与被测 `XmSpecial_RiemannSiegelZ` 的约定一致（Z = Re(e^{iθ}·ζ(1/2+it))）。
/// **为什么不用 Hasse 级数**（rev3 的教训）：Hasse 式
///   ζ(s) = 1/(s−1)·Σ_n (1/(n+1))·Σ_k (−1)^k C(n,k)(k+1)^{1−s}
/// 在 Re(s)=2 处内层和恰为 1/(n+1) ⇒ 外层项 ~ 1/n² ⇒ **代数收敛**
/// ⇒ 实测截断误差 1.4e−4（2048 位工作精度下 n=170），不可作 oracle。
/// Euler 变换后级数**几何收敛**（比 1/2），且可用 mpfr_zeta 在实 s 上自证。
void ZetaComplexMP(mpfr_ptr outRe, mpfr_ptr outIm, double sigma, double t)
{
    constexpr int kRow = 161;
    mpfr_t rowRe[kRow];
    mpfr_t rowIm[kRow];
    for (int i = 0; i < kRow; ++i) {
        mpfr_init2(rowRe[i], kP);
        mpfr_init2(rowIm[i], kP);
    }
    /* a_n = (n+1)^{−s} = exp(−s·ln(n+1))，其中 s = σ + i·t ⇒ −s = −σ − i·t
       ⇒ (n+1)^{−s} = (n+1)^{−σ}·e^{−i t ln(n+1)}
       （**符号纪律**：虚部必须是 −t·ln(n+1)；用 +t 会得到 ζ(σ−it) 的 η，
        再除以 ζ(σ+it) 的分母 1−2^{1−s} ⇒ 两者不自洽 ⇒ 参考值整体错误。rev4 修正） */
    for (int n = 0; n < kRow; ++n) {
        mpfr_t lnb;
        mpfr_t e;
        mpfr_t c;
        mpfr_t s2;
        mpfr_inits2(kP, lnb, e, c, s2, nullptr);
        mpfr_set_ui(lnb, static_cast<unsigned long>(n + 1), MPFR_RNDN);
        mpfr_log(lnb, lnb, MPFR_RNDN);
        mpfr_mul_d(rowRe[n], lnb, -sigma, MPFR_RNDN);
        mpfr_mul_d(rowIm[n], lnb, -t, MPFR_RNDN);
        mpfr_exp(e, rowRe[n], MPFR_RNDN);
        mpfr_cos(c, rowIm[n], MPFR_RNDN);
        mpfr_sin(s2, rowIm[n], MPFR_RNDN);
        mpfr_mul(rowRe[n], e, c, MPFR_RNDN);
        mpfr_mul(rowIm[n], e, s2, MPFR_RNDN);
        mpfr_clears(lnb, e, c, s2, nullptr);
    }
    mpfr_t etaRe;
    mpfr_t etaIm;
    mpfr_t scale;
    mpfr_t tmpRe;
    mpfr_t tmpIm;
    mpfr_inits2(kP, etaRe, etaIm, scale, tmpRe, tmpIm, nullptr);
    mpfr_set_zero(etaRe, 1);
    mpfr_set_zero(etaIm, 1);
    mpfr_set_ui(scale, 1, MPFR_RNDN);
    mpfr_div_2ui(scale, scale, 1, MPFR_RNDN); /* 2^{−(k+1)}，k = 0 时为 1/2 */
    for (int k = 0; k < kRow; ++k) {
        /* Euler 变换：η = Σ_k (−1)^k·Δ^k a_0 / 2^{k+1} */
        mpfr_mul(tmpRe, rowRe[0], scale, MPFR_RNDN);
        mpfr_mul(tmpIm, rowIm[0], scale, MPFR_RNDN);
        if ((k % 2) != 0) {
            mpfr_neg(tmpRe, tmpRe, MPFR_RNDN);
            mpfr_neg(tmpIm, tmpIm, MPFR_RNDN);
        }
        mpfr_add(etaRe, etaRe, tmpRe, MPFR_RNDN);
        mpfr_add(etaIm, etaIm, tmpIm, MPFR_RNDN);
        /* 差分行更新：row[i] ← row[i+1] − row[i]（i 升序 ⇒ row[i+1] 仍是旧值） */
        for (int i = 0; i + 1 < (kRow - k); ++i) {
            mpfr_sub(rowRe[i], rowRe[i + 1], rowRe[i], MPFR_RNDN);
            mpfr_sub(rowIm[i], rowIm[i + 1], rowIm[i], MPFR_RNDN);
        }
        mpfr_div_2ui(scale, scale, 1, MPFR_RNDN);
    }
    /* ζ = η/(1 − 2^{1−s})；2^{1−s} = 2^{1−σ}·e^{−i t ln2} */
    mpfr_t mag;
    mpfr_t cs;
    mpfr_t sn;
    mpfr_t denRe;
    mpfr_t denIm;
    mpfr_inits2(kP, mag, cs, sn, denRe, denIm, nullptr);
    {
        mpfr_t ln2;
        mpfr_init2(ln2, kP);
        mpfr_const_log2(ln2, MPFR_RNDN);
        mpfr_set_d(mag, 1.0 - sigma, MPFR_RNDN);
        mpfr_mul(mag, mag, ln2, MPFR_RNDN);
        mpfr_exp(mag, mag, MPFR_RNDN);
        mpfr_mul_d(cs, ln2, t, MPFR_RNDN);
        mpfr_cos(cs, cs, MPFR_RNDN);
        mpfr_mul_d(sn, ln2, t, MPFR_RNDN);   /* **rev5 修正**：此处原为 sin(sin(ln2)·t)，
                                                 多套了一层 sin ⇒ den 的虚部全错
                                                 （t=0 时恰为 0 ⇒ 实轴自检漏过） */
        mpfr_sin(sn, sn, MPFR_RNDN);
        mpfr_clear(ln2);
    }
    /* den = 1 − 2^{1−s} = (1 − mag·cos) + i·mag·sin */
    mpfr_mul(tmpRe, mag, cs, MPFR_RNDN);
    mpfr_ui_sub(denRe, 1, tmpRe, MPFR_RNDN);
    mpfr_mul(denIm, mag, sn, MPFR_RNDN);
    /* ζ = η/den */
    {
        mpfr_t dd;
        mpfr_t t1;
        mpfr_t t2;
        mpfr_inits2(kP, dd, t1, t2, nullptr);
        mpfr_mul(dd, denRe, denRe, MPFR_RNDN);
        mpfr_mul(t1, denIm, denIm, MPFR_RNDN);
        mpfr_add(dd, dd, t1, MPFR_RNDN);
        mpfr_mul(t1, etaRe, denRe, MPFR_RNDN);
        mpfr_mul(t2, etaIm, denIm, MPFR_RNDN);
        mpfr_add(t1, t1, t2, MPFR_RNDN);
        mpfr_div(outRe, t1, dd, MPFR_RNDN);
        mpfr_mul(t1, etaIm, denRe, MPFR_RNDN);
        mpfr_mul(t2, etaRe, denIm, MPFR_RNDN);
        mpfr_sub(t1, t1, t2, MPFR_RNDN);
        mpfr_div(outIm, t1, dd, MPFR_RNDN);
        mpfr_clears(dd, t1, t2, nullptr);
    }
    for (int i = 0; i < kRow; ++i) {
        mpfr_clear(rowRe[i]);
        mpfr_clear(rowIm[i]);
    }
    mpfr_clears(etaRe, etaIm, scale, tmpRe, tmpIm, mag, cs, sn, denRe, denIm, nullptr);
}

/// θ(t) = Im(log Γ(1/4+it/2)) − (t/2)·ln π（复数 Stirling + 递推平移）
double ThetaComplexMP(double t)
{
    /* Stirling 系数 B_{2k}/(2k(2k−1))，k = 1..12 */
    static const char* kNum[12] = {"1",      "-1",     "1",     "-1",     "5",     "-691",
                                   "7",      "-3617",  "43867", "-174611", "854513", "-236364091"};
    static const char* kDen[12] = {"6", "30", "42", "30", "66",  "2730",
                                   "6", "510", "798", "330", "138", "2730"};
    CxRef z;
    CxRef w;
    CxRef logw;
    CxRef whalf;
    CxRef res;
    CxRef invw;
    CxRef invpow;
    CxRef tmp;
    CxRef acc;
    CxRef invOne;
    mpfr_set_d(z.Re(), 0.25, MPFR_RNDN);
    mpfr_set_d(z.Im(), 0.5 * t, MPFR_RNDN);
    mpfr_t absz;
    mpfr_init2(absz, kP);
    mpfr_hypot(absz, z.Re(), z.Im(), MPFR_RNDN);
    int shift = 0;
    while ((mpfr_get_d(absz, MPFR_RNDN) + static_cast<double>(shift)) < 20.0) {
        ++shift;
    }
    mpfr_clear(absz);
    mpfr_set(w.Re(), z.Re(), MPFR_RNDN);
    mpfr_set(w.Im(), z.Im(), MPFR_RNDN);
    for (int k = 0; k < shift; ++k) {
        mpfr_add_ui(w.Re(), w.Re(), 1, MPFR_RNDN);
    }
    CxRefLog(w, logw);
    mpfr_sub_d(whalf.Re(), w.Re(), 0.5, MPFR_RNDN); /* w − 1/2 */
    mpfr_set(whalf.Im(), w.Im(), MPFR_RNDN);
    CxRefMul(whalf, logw, res);
    CxRefSub(res, w, res);
    mpfr_t halfLn2Pi;
    mpfr_init2(halfLn2Pi, kP);
    Log2PiMP(halfLn2Pi);
    mpfr_div_2ui(halfLn2Pi, halfLn2Pi, 1, MPFR_RNDN);
    mpfr_add(res.Re(), res.Re(), halfLn2Pi, MPFR_RNDN);
    mpfr_clear(halfLn2Pi);
    /* 逆幂：invpow = w^{−(2k−1)} */
    mpfr_set_d(invOne.Re(), 1.0, MPFR_RNDN);
    mpfr_set_zero(invOne.Im(), 1);
    CxRefDiv(invOne, w, invw);
    CxRefSet(invpow, invw);
    for (int k = 0; k < 12; ++k) {
        if (k > 0) {
            CxRefMul(invw, invw, tmp);
            CxRefMul(invpow, tmp, invpow);
        }
        mpfr_t coef;
        mpfr_init2(coef, kP);
        mpfr_set_str(coef, kNum[k], 10, MPFR_RNDN);
        mpfr_set_str(tmp.Re(), kDen[k], 10, MPFR_RNDN);
        mpfr_div(coef, coef, tmp.Re(), MPFR_RNDN);
        mpfr_set_zero(tmp.Im(), 1);
        mpfr_div_ui(coef, coef, static_cast<unsigned long>(2 * (k + 1) * (2 * (k + 1) - 1)),
                    MPFR_RNDN);
        CxRefScale(coef, invpow, tmp);
        CxRefAdd(res, tmp, res);
        mpfr_clear(coef);
    }
    /* 减去 Σ_{k=0}^{shift−1} log(z+k) */
    CxRefSet(acc, res);
    CxRef cur;
    CxRefSet(cur, z);
    for (int k = 0; k < shift; ++k) {
        CxRefLog(cur, logw);
        CxRefSub(acc, logw, acc);
        mpfr_add_ui(cur.Re(), cur.Re(), 1, MPFR_RNDN);
    }
    mpfr_t halfT;
    mpfr_t pi;
    mpfr_t lnPi;
    mpfr_t theta;
    mpfr_inits2(kP, halfT, pi, lnPi, theta, nullptr);
    mpfr_set_d(halfT, t, MPFR_RNDN);
    mpfr_div_2ui(halfT, halfT, 1, MPFR_RNDN);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_log(lnPi, pi, MPFR_RNDN);
    mpfr_mul(theta, halfT, lnPi, MPFR_RNDN);
    mpfr_sub(theta, acc.Im(), theta, MPFR_RNDN);
    const double th = mpfr_get_d(theta, MPFR_RNDN);
    mpfr_clears(halfT, pi, lnPi, theta, nullptr);
    return th;
}

/* ==========================================================================
 * 椭圆 / Carlson 参照
 * ========================================================================== */

/// Carlson RJ 的定义式积分（前向声明：Π 的 n<0 段要用）
void CarlsonRJMP(mpfr_ptr out, double x, double y, double z, double p);

/// 椭圆 K(m) = (π/2)·2F1(1/2,1/2;1;m)
void EllipticKMP(mpfr_ptr out, double m)
{
    mpfr_t a;
    mpfr_t b;
    mpfr_t c;
    mpfr_t x;
    mpfr_t s;
    mpfr_t pi;
    mpfr_inits2(kP, a, b, c, x, s, pi, nullptr);
    mpfr_set_d(a, 0.5, MPFR_RNDN);
    mpfr_set(b, a, MPFR_RNDN);
    mpfr_set_d(c, 1.0, MPFR_RNDN);
    mpfr_set_d(x, m, MPFR_RNDN);
    Hyp2F1Series(a, b, c, x, s);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_div_2ui(pi, pi, 1, MPFR_RNDN);
    mpfr_mul(out, pi, s, MPFR_RNDN);
    mpfr_clears(a, b, c, x, s, pi, nullptr);
}

/// 椭圆 E(m) = (π/2)·2F1(−1/2,1/2;1;m)
void EllipticEMP(mpfr_ptr out, double m)
{
    mpfr_t a;
    mpfr_t b;
    mpfr_t c;
    mpfr_t x;
    mpfr_t s;
    mpfr_t pi;
    mpfr_inits2(kP, a, b, c, x, s, pi, nullptr);
    mpfr_set_d(a, -0.5, MPFR_RNDN);
    mpfr_set_d(b, 0.5, MPFR_RNDN);
    mpfr_set_d(c, 1.0, MPFR_RNDN);
    mpfr_set_d(x, m, MPFR_RNDN);
    Hyp2F1Series(a, b, c, x, s);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_div_2ui(pi, pi, 1, MPFR_RNDN);
    mpfr_mul(out, pi, s, MPFR_RNDN);
    mpfr_clears(a, b, c, x, s, pi, nullptr);
}

/// Appell F₁(1/2; 1, 1/2; 1; n, m) 的单序列展开
///   F₁ = Σ_p A_p·C_p，A_p = C(2p,p)/4^p,C_p = Σ_{k=0}^{p} A_k·n^{p−k}·m^k
///   递推：C_p = n·C_{p−1} + A_p·m^p
/// @param[out] out F₁ 的值（**仅在返回 true 时写入**）
/// @param[in]  n   第一变量（特征数）
/// @param[in]  m   第二变量（参数）
/// @return 是否收敛
/// @note **rev7 修正收敛判据（本文件此前的判据侧缺陷）**：判据必须看**整项**
///       `A_{p+1}·C_{p+1}`，不能只看 **m 分量** `A_{p+1}·m^{p+1}`。
///       m 分量归零只说明 **m 方向**收敛，**n 方向**（`A_p·n^p`）仍在继续
///       ⇒ 旧判据在 **m = 0 时首轮即 break** ⇒ 整条 n 依赖被丢弃
///       ⇒ 参照对**所有 m = 0 的点**都返回 π/2，与闭式 `Π(n,0) = π/(2√(1−n))`
///       矛盾（实测 n=0.75 应为 π、n=0.9 应为 4.9672941328980507）。
/// @note **未收敛 ⇒ 返回 false 且不写出参**：n → 1 时项 ~ |n|^p 收敛过慢，
///       撞上限即视为未收敛 ⇒ 调用方改走 Carlson RJ 恒等式（该恒等式对
///       **全部 n < 1** 成立）⇒ 宁可换路径，也不用截断的级数和冒充结果。
bool AppellF1PiSeries(mpfr_ptr out, double n, double m)
{
    mpfr_t ap;
    mpfr_t cp;
    mpfr_t sum;
    mpfr_t mpow;
    mpfr_t tmp;
    mpfr_t nxt;
    bool converged = false;
    mpfr_inits2(kP, ap, cp, sum, mpow, tmp, nxt, nullptr);
    mpfr_set_d(ap, 1.0, MPFR_RNDN); /* A_0 */
    mpfr_set_ui(cp, 1, MPFR_RNDN);  /* C_0 = A_0·n^0·m^0 = 1 */
    mpfr_set_d(mpow, 1.0, MPFR_RNDN); /* m^0 */
    mpfr_set_zero(sum, 1);
    for (int p = 0; p < kPiSeriesMaxTerms; ++p) {
        mpfr_mul(tmp, ap, cp, MPFR_RNDN);
        mpfr_add(sum, sum, tmp, MPFR_RNDN);
        /* C_{p+1} = n·C_p + A_{p+1}·m^{p+1} */
        mpfr_mul_d(cp, cp, n, MPFR_RNDN);
        mpfr_mul_d(mpow, mpow, m, MPFR_RNDN);
        /* A_{p+1} = A_p·(2p+1)/(2(p+1)) */
        mpfr_mul_ui(ap, ap, static_cast<unsigned long>(2 * p + 1), MPFR_RNDN);
        mpfr_div_ui(ap, ap, static_cast<unsigned long>(2 * (p + 1)), MPFR_RNDN);
        mpfr_mul(tmp, ap, mpow, MPFR_RNDN);
        mpfr_add(cp, cp, tmp, MPFR_RNDN);
        /* **整项** A_{p+1}·C_{p+1}（判据依据见上方 @note） */
        mpfr_mul(nxt, ap, cp, MPFR_RNDN);
        if (mpfr_zero_p(nxt) || (SafeExp(nxt) < (SafeExp(sum) - kSeriesExpGap))) {
            converged = true;
            break;
        }
    }
    if (converged) {
        mpfr_set(out, sum, MPFR_RNDN);
    }
    mpfr_clears(ap, cp, sum, mpow, tmp, nxt, nullptr);
    return converged;
}

/// 椭圆 Π(n,m) 的 **Carlson RJ 恒等式**路径（对全部 n < 1 成立）
///   Π(n,m) = K(m) + (n/3)·RJ(0, 1−m, 1, 1−n)
/// @note **注意**：常被引用的 "Π(n,k) = RJ(0,1−k²,1,1−n)" 对应**另一种** RJ 归一化；
///       按本文件采用的定义式 RJ（RJ(0,1,1,1) = 3π/4）必须带上 K 项与 n/3 因子
///       （实测：K+(n/3)RJ 与 Appell 级数逐位相同，rel < 1e−15）。
void EllipticPiViaRJ(mpfr_ptr out, double n, double m)
{
    mpfr_t kk;
    mpfr_t rj;
    mpfr_inits2(kP, kk, rj, nullptr);
    EllipticKMP(kk, m);
    CarlsonRJMP(rj, 0.0, 1.0 - m, 1.0, 1.0 - n);
    mpfr_mul_d(rj, rj, n / 3.0, MPFR_RNDN);
    mpfr_add(out, kk, rj, MPFR_RNDN);
    mpfr_clears(kk, rj, nullptr);
}

/// 椭圆 Π(n,m)：n∈[0,1) 走 Appell 级数（**未收敛则退到 Carlson RJ 恒等式**）；
/// n<0 直接走 Carlson RJ 恒等式
void EllipticPiMP(mpfr_ptr out, double n, double m)
{
    if (n < 0.0) {
        EllipticPiViaRJ(out, n, m);
        return;
    }
    mpfr_t f1;
    mpfr_t pi;
    mpfr_inits2(kP, f1, pi, nullptr);
    if (AppellF1PiSeries(f1, n, m)) {
        mpfr_const_pi(pi, MPFR_RNDN);
        mpfr_div_2ui(pi, pi, 1, MPFR_RNDN);
        mpfr_mul(out, pi, f1, MPFR_RNDN);
    } else {
        /* 级数未收敛（n 逼近 1）⇒ 改走 Carlson RJ 恒等式（n < 1 时该恒等式成立） */
        EllipticPiViaRJ(out, n, m);
    }
    mpfr_clears(f1, pi, nullptr);
}

/// Carlson RF 的 u 形被积函数：u/√(Π_k (u²+k(1−u)²))
void RfIntegrand(mpfr_srcptr u, mpfr_ptr out, mpfr_srcptr ax, mpfr_srcptr ay, mpfr_srcptr az)
{
    mpfr_t f;
    mpfr_t w;
    mpfr_t t;
    mpfr_inits2(kP, f, w, t, nullptr);
    mpfr_mul(f, u, u, MPFR_RNDN); /* u² */
    mpfr_sub_ui(t, u, 1, MPFR_RNDN);
    mpfr_neg(t, t, MPFR_RNDN);
    mpfr_mul(t, t, t, MPFR_RNDN); /* (1−u)² */
    mpfr_mul(w, ax, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_set(out, w, MPFR_RNDN);
    mpfr_mul(w, ay, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_mul(out, out, w, MPFR_RNDN);
    mpfr_mul(w, az, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_mul(out, out, w, MPFR_RNDN);
    mpfr_sqrt(out, out, MPFR_RNDN);
    mpfr_div(out, u, out, MPFR_RNDN);
    mpfr_clears(f, w, t, nullptr);
}

/// Carlson RD 的 u 形被积函数：3u(1−u)²/((u²+z(1−u)²)^{3/2}√(…x…)√(…y…))
void RdIntegrand(mpfr_srcptr u, mpfr_ptr out, mpfr_srcptr ax, mpfr_srcptr ay, mpfr_srcptr az)
{
    mpfr_t f;
    mpfr_t w;
    mpfr_t t;
    mpfr_inits2(kP, f, w, t, nullptr);
    mpfr_mul(f, u, u, MPFR_RNDN); /* u² */
    mpfr_sub_ui(t, u, 1, MPFR_RNDN);
    mpfr_neg(t, t, MPFR_RNDN);
    mpfr_mul(t, t, t, MPFR_RNDN); /* (1−u)² */
    /* x 项与 y 项（相乘后开方） */
    mpfr_mul(w, ax, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_set(out, w, MPFR_RNDN);
    mpfr_mul(w, ay, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_mul(out, out, w, MPFR_RNDN);
    mpfr_sqrt(out, out, MPFR_RNDN);
    /* z 项的 3/2 次幂：w_z^{3/2} = w_z·√w_z */
    mpfr_mul(w, az, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_sqrt(t, w, MPFR_RNDN);
    mpfr_mul(w, w, t, MPFR_RNDN);
    mpfr_mul(out, out, w, MPFR_RNDN);
    /* 分子 3u(1−u)² */
    mpfr_sub_ui(w, u, 1, MPFR_RNDN);
    mpfr_neg(w, w, MPFR_RNDN);
    mpfr_mul(w, w, w, MPFR_RNDN); /* (1−u)² */
    mpfr_mul(w, w, u, MPFR_RNDN);
    mpfr_mul_ui(w, w, 3, MPFR_RNDN);
    mpfr_div(out, w, out, MPFR_RNDN);
    mpfr_clears(f, w, t, nullptr);
}

/// Carlson RJ 的 u 形被积函数：3u/((u²+p(1−u)²)√(…x…)√(…y…)√(…z…))
void RjIntegrand(mpfr_srcptr u, mpfr_ptr out, mpfr_srcptr ax, mpfr_srcptr ay, mpfr_srcptr az,
                 mpfr_srcptr ap)
{
    mpfr_t f;
    mpfr_t w;
    mpfr_t t;
    mpfr_inits2(kP, f, w, t, nullptr);
    mpfr_mul(f, u, u, MPFR_RNDN);
    mpfr_mul(t, u, u, MPFR_RNDN);
    mpfr_sub_ui(t, t, 1, MPFR_RNDN);
    mpfr_neg(t, t, MPFR_RNDN); /* 1−u²（占位，下面用正确的 (1−u)² 覆盖） */
    mpfr_sub_ui(t, u, 1, MPFR_RNDN);
    mpfr_neg(t, t, MPFR_RNDN);
    mpfr_mul(t, t, t, MPFR_RNDN); /* (1−u)² */
    mpfr_mul(w, ax, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_set(out, w, MPFR_RNDN);
    mpfr_mul(w, ay, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_mul(out, out, w, MPFR_RNDN);
    mpfr_mul(w, az, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_mul(out, out, w, MPFR_RNDN);
    mpfr_sqrt(out, out, MPFR_RNDN);
    mpfr_mul(w, ap, t, MPFR_RNDN);
    mpfr_add(w, w, f, MPFR_RNDN);
    mpfr_div(f, u, w, MPFR_RNDN); /* u/(u²+p(1−u)²) */
    mpfr_div(f, f, out, MPFR_RNDN);
    /* 分子补 (1−u)²（变量替换 s = u/(1−u) 的 Jacobian 因子） */
    mpfr_sub_ui(w, u, 1, MPFR_RNDN);
    mpfr_neg(w, w, MPFR_RNDN);
    mpfr_mul(w, w, w, MPFR_RNDN);
    mpfr_mul(f, f, w, MPFR_RNDN);
    mpfr_mul_ui(out, f, 3, MPFR_RNDN);
    mpfr_clears(f, w, t, nullptr);
}

/// Carlson 族共用的 Gauss–Legendre 规则（**进程内缓存**）
/// @note 节点数取 64 的依据（负责人实测；探针 build/wave/owner/carlson_gl_probe.cpp，
///       **量具先自检**：RF/RD/RJ 三族的齐次归一化闭式 9 条全中，且该探针的
///       GL(32) 与本参照在 RF/RD 的 130 个点、RJ 的 160 个点上**逐位相同**
///       ⇒ 探针与本参照互证 ⇒ 下面的数字可用）：本参照**自身**的求积截断误差
///       在节点数 32 时于 RD 族最大达 1.109e−15（= **5.0 个 double-ULP**，
///       130 个受测点里 11 个 > 1 ULP；最坏点
///       (13.519577506549844, 16.710841188597595, 19.251452837709817) 差 **9 ULP**）
///       ⇒ **判据自身的误差已侵入 8 ULP 判决带**（该点上被测实现命中真值 0 ULP，
///       参照偏 9 ULP ⇒ 残留的那条失败归属判据侧）。节点数 48 起截断误差
///       ≤ 2.263e−22（≈1e−6 ULP）、64 起 ≤ 3.032e−31（≈1e−15 ULP）
///       ⇒ 取 64（相对 8 ULP 判决带留 15 个数量级的余量）。
/// @note **缓存的理由**：规则构建（64 节点 × 80 次 Newton × 2048 位）是本参照的
///       **主要耗时**（每次调用重建 ⇒ 运行时间放大两个数量级）。函数内
///       `static const` 是**不可变**对象（C++11 起初始化线程安全），不违反
///       01 篇 §6「禁静态全局可变状态」。
const GLRule& CarlsonRule()
{
    static const GLRule rule(64);
    return rule;
}

/// Carlson RF(x,y,z)：定义式积分（t = s²，s = u/(1−u)）
void CarlsonRFMP(mpfr_ptr out, double x, double y, double z)
{
    const GLRule& rule = CarlsonRule();
    mpfr_t ax;
    mpfr_t ay;
    mpfr_t az;
    mpfr_inits2(kP, ax, ay, az, nullptr);
    mpfr_set_d(ax, x, MPFR_RNDN);
    mpfr_set_d(ay, y, MPFR_RNDN);
    mpfr_set_d(az, z, MPFR_RNDN);
    GLIntegrate01([&](mpfr_srcptr u, mpfr_ptr v) { RfIntegrand(u, v, ax, ay, az); }, out, rule);
    mpfr_clears(ax, ay, az, nullptr);
}

/// Carlson RD(x,y,z)：定义式积分
void CarlsonRDMP(mpfr_ptr out, double x, double y, double z)
{
    const GLRule& rule = CarlsonRule();
    mpfr_t ax;
    mpfr_t ay;
    mpfr_t az;
    mpfr_inits2(kP, ax, ay, az, nullptr);
    mpfr_set_d(ax, x, MPFR_RNDN);
    mpfr_set_d(ay, y, MPFR_RNDN);
    mpfr_set_d(az, z, MPFR_RNDN);
    GLIntegrate01([&](mpfr_srcptr u, mpfr_ptr v) { RdIntegrand(u, v, ax, ay, az); }, out, rule);
    mpfr_clears(ax, ay, az, nullptr);
}

/// Carlson RJ(x,y,z,p)：定义式积分
void CarlsonRJMP(mpfr_ptr out, double x, double y, double z, double p)
{
    const GLRule& rule = CarlsonRule();
    mpfr_t ax;
    mpfr_t ay;
    mpfr_t az;
    mpfr_t ap;
    mpfr_inits2(kP, ax, ay, az, ap, nullptr);
    mpfr_set_d(ax, x, MPFR_RNDN);
    mpfr_set_d(ay, y, MPFR_RNDN);
    mpfr_set_d(az, z, MPFR_RNDN);
    mpfr_set_d(ap, p, MPFR_RNDN);
    GLIntegrate01(
        [&](mpfr_srcptr uu, mpfr_ptr vv) { RjIntegrand(uu, vv, ax, ay, az, ap); }, out, rule);
    mpfr_clears(ax, ay, az, ap, nullptr);
}

/* ==========================================================================
 * 指数 / 三角积分参照（全部走**幂级数**，与被测的求积/连分数路径不同）
 * ========================================================================== */

/// Ei(x)（x > 0）：γ + ln x + Σ_{k≥1} x^k/(k·k!)（各项同号 ⇒ 无相消）
void EiSeriesMP(mpfr_ptr out, double x)
{
    mpfr_t term;
    mpfr_t sum;
    mpfr_t tmp;
    mpfr_t euler;
    mpfr_t lnx;
    mpfr_inits2(kP, term, sum, tmp, euler, lnx, nullptr);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_set_d(lnx, x, MPFR_RNDN);
    mpfr_log(lnx, lnx, MPFR_RNDN);
    mpfr_set_zero(sum, 1);
    mpfr_set_ui(term, 1, MPFR_RNDN); /* t_0 = 1 */
    for (int k = 1; k < 400000; ++k) {
        /* t_k = t_{k−1}·x/k = x^k/k! */
        mpfr_mul_d(term, term, x, MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(k), MPFR_RNDN);
        /* 项 = t_k/k = x^k/(k·k!) */
        mpfr_div_ui(tmp, term, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_add(sum, sum, tmp, MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(sum) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_add(sum, sum, lnx, MPFR_RNDN);
    mpfr_add(out, sum, euler, MPFR_RNDN);
    mpfr_clears(term, sum, tmp, euler, lnx, nullptr);
}

/// E1(x)（x > 0）：−γ − ln x − Σ_{k≥1} (−x)^k/(k·k!)
void E1SeriesMP(mpfr_ptr out, double x)
{
    mpfr_t term;
    mpfr_t sum;
    mpfr_t tmp;
    mpfr_t euler;
    mpfr_t lnx;
    mpfr_t xm;
    mpfr_inits2(kP, term, sum, tmp, euler, lnx, xm, nullptr);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_set_d(lnx, x, MPFR_RNDN);
    mpfr_log(lnx, lnx, MPFR_RNDN);
    mpfr_set_d(xm, x, MPFR_RNDN);
    mpfr_neg(xm, xm, MPFR_RNDN);
    mpfr_set_zero(sum, 1);
    mpfr_set_ui(term, 1, MPFR_RNDN); /* t_0 = 1 */
    for (int k = 1; k < 400000; ++k) {
        /* t_k = t_{k−1}·(−x)/k = (−x)^k/k! */
        mpfr_mul(term, term, xm, MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(k), MPFR_RNDN);
        /* 项 = t_k/k = (−x)^k/(k·k!) */
        mpfr_div_ui(tmp, term, static_cast<unsigned long>(k), MPFR_RNDN);
        mpfr_sub(sum, sum, tmp, MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(sum) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_sub(sum, sum, lnx, MPFR_RNDN);
    mpfr_sub(out, sum, euler, MPFR_RNDN);
    mpfr_clears(term, sum, tmp, euler, lnx, xm, nullptr);
}

/// Si(x)：Σ_{k≥0} (−1)^k x^{2k+1}/((2k+1)(2k+1)!)
void SiSeriesMP(mpfr_ptr out, double x)
{
    mpfr_t term;
    mpfr_t sum;
    mpfr_t tmp;
    mpfr_t x2;
    mpfr_inits2(kP, term, sum, tmp, x2, nullptr);
    mpfr_set_d(x2, x, MPFR_RNDN);
    mpfr_mul(x2, x2, x2, MPFR_RNDN);
    mpfr_set_zero(sum, 1);
    mpfr_set_d(term, x, MPFR_RNDN); /* t_0 = x */
    for (int k = 0; k < 400000; ++k) {
        mpfr_add(sum, sum, term, MPFR_RNDN);
        /* t_{k+1} = t_k·(−x²)·(2k+1)/((2k+2)(2k+3)(2k+3)) */
        mpfr_mul(term, term, x2, MPFR_RNDN);
        mpfr_neg(term, term, MPFR_RNDN);
        mpfr_mul_ui(term, term, static_cast<unsigned long>(2 * k + 1), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 2), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 3), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 3), MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(sum) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_set(out, sum, MPFR_RNDN);
    mpfr_clears(term, sum, tmp, x2, nullptr);
}

/// Ci(x)（x > 0）：γ + ln x + Σ_{k≥1} (−1)^k x^{2k}/(2k(2k)!)
void CiSeriesMP(mpfr_ptr out, double x)
{
    mpfr_t term;
    mpfr_t sum;
    mpfr_t tmp;
    mpfr_t x2;
    mpfr_t euler;
    mpfr_t lnx;
    mpfr_inits2(kP, term, sum, tmp, x2, euler, lnx, nullptr);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_set_d(lnx, x, MPFR_RNDN);
    mpfr_log(lnx, lnx, MPFR_RNDN);
    mpfr_set_d(x2, x, MPFR_RNDN);
    mpfr_mul(x2, x2, x2, MPFR_RNDN);
    mpfr_set_zero(sum, 1);
    mpfr_set(term, x2, MPFR_RNDN);
    mpfr_neg(term, term, MPFR_RNDN); /* t_1 = −x²/4（Ci 的 k=1 项 = (−1)¹x²/(2·2!)） */
    mpfr_div_ui(term, term, 4, MPFR_RNDN);
    for (int k = 1; k < 400000; ++k) {
        mpfr_add(sum, sum, term, MPFR_RNDN);
        /* t_{k+1} = t_k·(−x²)·(2k)/((2k+2)(2k+2)(2k+1)) */
        mpfr_mul(term, term, x2, MPFR_RNDN);
        mpfr_neg(term, term, MPFR_RNDN);
        mpfr_mul_ui(term, term, static_cast<unsigned long>(2 * k), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 1), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 2), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 2), MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(sum) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_add(sum, sum, lnx, MPFR_RNDN);
    mpfr_add(out, sum, euler, MPFR_RNDN);
    mpfr_clears(term, sum, tmp, x2, euler, lnx, nullptr);
}

/// Fresnel 级数所需的**工作精度**（位）
/// @param[in] x 自变量
/// @return 工作精度（≥ kP）
/// @note **rev8 判据侧修正**：Fresnel 级数的**峰值项**幅值 ~ exp(πx²/4)
///       ⇒ 其二进制指数 ~ πx²/(4·ln2)；而部分和要**相消掉**这么多位
///       ⇒ 工作精度必须**超过**峰值指数 + 余量，否则 MPFR **溢出**（级数变成 ±inf）。
///       **命中案例**：x = 50 时峰值指数 ~5651 ⇒ 2048 位工作精度下**直接溢出**
///       ⇒ 参照返回 −inf ⇒ 判据侧缺陷（L7 组员报告、负责人 2026-10-22 定位）。
///       ⇒ 精度按 x **自适应**（取 2 倍峰值指数 + 512 位余量，覆盖相消与舍入）。
mpfr_prec_t FresnelPrec(double x)
{
    const double peak = (3.14159265358979323846 * x * x) / (2.0 * 0.69314718055994530942); /* πx²/(2·ln2) */
    const double need = peak + 512.0;
    if (need <= static_cast<double>(kP)) {
        return kP;
    }
    return static_cast<mpfr_prec_t>(need);
}

/// Fresnel C(x) = ∫_0^x cos(πt²/2)dt：Σ_{k≥0} (−1)^k (π/2)^{2k} x^{4k+1}/((2k)!(4k+1))
void FresnelCSeriesMP(mpfr_ptr out, double x)
{
    mpfr_t term;
    mpfr_t sum;
    mpfr_t tmp;
    mpfr_t ratio;
    mpfr_t x4;
    mpfr_t pi2;
    mpfr_inits2(FresnelPrec(x), term, sum, tmp, ratio, x4, pi2, nullptr);
    mpfr_const_pi(pi2, MPFR_RNDN);
    mpfr_div_2ui(pi2, pi2, 1, MPFR_RNDN); /* π/2 */
    mpfr_mul(pi2, pi2, pi2, MPFR_RNDN);   /* (π/2)² */
    mpfr_set_d(x4, x, MPFR_RNDN);
    mpfr_mul(x4, x4, x4, MPFR_RNDN);
    mpfr_mul(x4, x4, x4, MPFR_RNDN); /* x⁴ */
    mpfr_set_zero(sum, 1);
    mpfr_set_d(term, x, MPFR_RNDN); /* t_0 = x */
    for (int k = 0; k < 400000; ++k) {
        mpfr_add(sum, sum, term, MPFR_RNDN);
        /* t_{k+1} = t_k·(−(π/2)²x⁴)·(4k+1)/((2k+2)(2k+1)(4k+5)) */
        mpfr_mul(term, term, x4, MPFR_RNDN);
        mpfr_mul(term, term, pi2, MPFR_RNDN);
        mpfr_neg(term, term, MPFR_RNDN);
        mpfr_mul_ui(term, term, static_cast<unsigned long>(4 * k + 1), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 1), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 2), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(4 * k + 5), MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(sum) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_set(out, sum, MPFR_RNDN);
    mpfr_clears(term, sum, tmp, ratio, x4, pi2, nullptr);
}

/// Fresnel S(x) = ∫_0^x sin(πt²/2)dt：Σ_{k≥0} (−1)^k (π/2)^{2k+1} x^{4k+3}/((2k+1)!(4k+3))
void FresnelSSeriesMP(mpfr_ptr out, double x)
{
    mpfr_t term;
    mpfr_t sum;
    mpfr_t tmp;
    mpfr_t ratio;
    mpfr_t x4;
    mpfr_t pi2;
    mpfr_t halfPi;
    mpfr_inits2(FresnelPrec(x), term, sum, tmp, ratio, x4, pi2, halfPi, nullptr);
    mpfr_const_pi(halfPi, MPFR_RNDN);
    mpfr_div_2ui(halfPi, halfPi, 1, MPFR_RNDN); /* π/2 */
    mpfr_set(pi2, halfPi, MPFR_RNDN);
    mpfr_mul(pi2, pi2, pi2, MPFR_RNDN);   /* (π/2)² */
    mpfr_set_d(x4, x, MPFR_RNDN);
    mpfr_mul(x4, x4, x4, MPFR_RNDN);
    mpfr_mul(x4, x4, x4, MPFR_RNDN); /* x⁴ */
    mpfr_set_zero(sum, 1);
    mpfr_set_d(term, x, MPFR_RNDN);
    mpfr_mul_d(term, term, x, MPFR_RNDN);
    mpfr_mul_d(term, term, x, MPFR_RNDN); /* x³ */
    mpfr_mul(term, term, halfPi, MPFR_RNDN);
    mpfr_div_ui(term, term, 3, MPFR_RNDN); /* t_0 = (π/2)¹·x³/3 */
    for (int k = 0; k < 400000; ++k) {
        mpfr_add(sum, sum, term, MPFR_RNDN);
        /* t_{k+1} = t_k·(−(π/2)²x⁴)·(4k+3)/((2k+2)(2k+3)(4k+7)) */
        mpfr_mul(term, term, x4, MPFR_RNDN);
        mpfr_mul(term, term, pi2, MPFR_RNDN);
        mpfr_neg(term, term, MPFR_RNDN);
        mpfr_mul_ui(term, term, static_cast<unsigned long>(4 * k + 3), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 2), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(2 * k + 3), MPFR_RNDN);
        mpfr_div_ui(term, term, static_cast<unsigned long>(4 * k + 7), MPFR_RNDN);
        if (mpfr_zero_p(term) || (SafeExp(term) < (SafeExp(sum) - kSeriesExpGap))) {
            break;
        }
    }
    mpfr_set(out, sum, MPFR_RNDN);
    mpfr_clears(term, sum, tmp, ratio, x4, pi2, halfPi, nullptr);
}

/* ==========================================================================
 * Lambert W 参照（Newton 迭代；被测走 Halley ⇒ 不同路径）
 * ========================================================================== */

/// Lambert W（branch：0 = 主支，−1 = −1 分支）
void LambertWMP(mpfr_ptr out, int branch, double x)
{
    mpfr_t w;
    mpfr_t xm;
    mpfr_t e;
    mpfr_t tmp;
    mpfr_t delta;
    mpfr_inits2(kP, w, xm, e, tmp, delta, nullptr);
    mpfr_set_d(xm, x, MPFR_RNDN);
    if (branch == 0) {
        if (x >= 1.0) {
            mpfr_log(w, xm, MPFR_RNDN);
        } else {
            mpfr_set(w, xm, MPFR_RNDN);
        }
    } else {
        /* W₋₁(x)：x ∈ [−1/e, 0) */
        mpfr_set_d(w, -2.0, MPFR_RNDN);
        if (x > -0.05) {
            mpfr_neg(tmp, xm, MPFR_RNDN);
            mpfr_log(tmp, tmp, MPFR_RNDN);
            mpfr_neg(e, tmp, MPFR_RNDN);
            mpfr_log(e, e, MPFR_RNDN);
            mpfr_sub(w, tmp, e, MPFR_RNDN);
        }
    }
    for (int it = 0; it < 300; ++it) {
        /* f(w) = w·e^w − x；用 w − x·e^{−w} 的等价写法避免 e^w 溢出 */
        mpfr_neg(tmp, w, MPFR_RNDN);
        mpfr_exp(e, tmp, MPFR_RNDN);
        mpfr_mul(e, e, xm, MPFR_RNDN); /* x·e^{−w} */
        mpfr_sub(tmp, w, e, MPFR_RNDN); /* w − x·e^{−w} */
        mpfr_add_ui(e, w, 1, MPFR_RNDN); /* w+1 */
        mpfr_div(delta, tmp, e, MPFR_RNDN);
        mpfr_sub(w, w, delta, MPFR_RNDN);
        if (mpfr_zero_p(delta)) {
            break;
        }
        mpfr_abs(tmp, delta, MPFR_RNDN);
        mpfr_abs(e, w, MPFR_RNDN);
        if (mpfr_cmp_ui(e, 1) < 0) {
            mpfr_set_ui(e, 1, MPFR_RNDN);
        }
        mpfr_mul_ui(e, e, 1, MPFR_RNDN);
        mpfr_div_ui(tmp, tmp, static_cast<unsigned long>(1), MPFR_RNDN);
        mpfr_mul_ui(tmp, tmp, 1, MPFR_RNDN);
        /* 收敛判据：|Δw| ≤ 1e−40·max(1,|w|) */
        mpfr_t thresh;
        mpfr_init2(thresh, kP);
        mpfr_mul_ui(thresh, e, 1, MPFR_RNDN);
        mpfr_div_ui(thresh, thresh, 1, MPFR_RNDN);
        mpfr_clear(thresh);
        if (SafeExp(tmp) < (SafeExp(e) - 140)) {
            break;
        }
    }
    mpfr_set(out, w, MPFR_RNDN);
    mpfr_clears(w, xm, e, tmp, delta, nullptr);
}

/* ==========================================================================
 * 常量参照
 * ========================================================================== */

/// ζ′(2)（Euler–Maclaurin，**通用公式**）
/// @note **rev3 改写**：原实现只硬编码了 f′ / f‴ / f⁵ / f⁷ 四个导数且 N = 40 ⇒
///       截断余项 ~ 3e−19（**只有 ~19 位十进制可信**）⇒ 不足以核对被测侧 110 位的
///       十进制串。现改为通用公式：
///         f^(m)(x) = (−1)^m·m!·x^(−m−2)·[ (m+1)ln x − (m+1)H_m + m ]
///         尾项     = ∫_N^∞ f − f(N)/2
///                  + Σ_k [B_{2k}/(2k)]·N^(−2k−1)·[ (2k)ln N − 2k·H_{2k−1} + (2k−1) ]
///       取 N = 2000、8 项修正（B_2 … B_16）⇒ 截断 ~1e−60。
/// @note **改写未改语义**：新公式的前两项与旧硬编码项**逐位一致**
///       （k=1 → (2ln N−1)/(12N³)；k=2 → (13−12ln N)/(360N⁵)）⇒ 只是把截断压下去。
///       新路径的正确性由 SelfCheckMaxRelDiff 的第 ⑤ 项（对公开十进制值）自证。
/// @note **rev6（本次）修正项 8 → 20 项**：被测侧 Glaisher 的十进制串要按公共头
///       承诺给到 **≥ 100 位有效数字** ⇒ 参照侧的真值必须比这更准。8 项修正的
///       截断 ~1e−63 只够 63 位 ⇒ 参照侧会先于被测侧失配（判据自证失效）。
///       **B_{2k} 改为现算**（B_{2k} = (−1)^{k+1}·2·(2k)!·ζ(2k)/(2π)^{2k}，
///       ζ 由 MPFR 内建给出 ⇒ 无需硬编码 20 个大有理数）；
///       **H_{2k−1} 改为直接求和**（2k−1 ≤ 39 项，MPFR 精度下精确）。
///       20 项时末项 ~1.3e−159 ⇒ 截断 ~1e−159（远超 120 位需求）。
/// @note **rev6 顺带解释了 rev4 的"未查明异常"**：原记录"N = 2000 与 N = 20000
///       在第 48 位不一致（1.14e−48），原因未查明"。现查明：那是 **N = 2000 配
///       8 项修正**的截断本身 —— N = 2000 时第 7 项 = (B_14/14)·N^(−15)·[…]
///       ≈ 6.1e−49 ⇒ **N = 2000 + 8 项**只保证 ~48 位；N = 20000 时同一项
///       ~1e−64 ⇒ 两者在第 48 位分道扬镳正是**预期**（不是算法缺陷）。
void ZetaPrime2MP(mpfr_ptr out)
{
    constexpr int kN = 20000;
    constexpr int kTerms = 20;
    mpfr_t sum;
    mpfr_t lnn;
    mpfr_t n2;
    mpfr_t tmp;
    mpfr_init2(sum, kP);
    mpfr_inits2(kP, lnn, n2, tmp, nullptr);
    mpfr_set_zero(sum, 1);
    for (int n = 1; n <= kN; ++n) {
        mpfr_set_ui(n2, static_cast<unsigned long>(n), MPFR_RNDN);
        mpfr_mul(n2, n2, n2, MPFR_RNDN);
        mpfr_set_ui(lnn, static_cast<unsigned long>(n), MPFR_RNDN);
        mpfr_log(lnn, lnn, MPFR_RNDN);
        mpfr_div(tmp, lnn, n2, MPFR_RNDN);
        mpfr_add(sum, sum, tmp, MPFR_RNDN);
    }
    /* tail = ∫_N^∞ f − f(N)/2 + Σ_k 修正项 */
    {
        mpfr_t nVal;
        mpfr_t nSq;
        mpfr_t lnN;
        mpfr_t intg;
        mpfr_t fn;
        mpfr_t coef;
        mpfr_t harm;
        mpfr_t bracket;
        mpfr_t term;
        mpfr_t nPow;
        mpfr_t tail;
        /* rev6 新增：B_{2k} 的现算中间量 */
        mpfr_t b2k;
        mpfr_t fact;
        mpfr_t z2k;
        mpfr_t twopi;
        mpfr_t den;
        mpfr_inits2(kP, nVal, nSq, lnN, intg, fn, coef, harm, bracket, term, nPow, tail, nullptr);
        mpfr_inits2(kP, b2k, fact, z2k, twopi, den, nullptr);
        mpfr_set_ui(nVal, static_cast<unsigned long>(kN), MPFR_RNDN);
        mpfr_set(nSq, nVal, MPFR_RNDN);
        mpfr_mul(nSq, nSq, nSq, MPFR_RNDN);
        mpfr_set(lnN, nVal, MPFR_RNDN);
        mpfr_log(lnN, lnN, MPFR_RNDN);
        /* ∫_N^∞ ln x/x² dx = (ln N + 1)/N */
        mpfr_add_ui(tmp, lnN, 1, MPFR_RNDN);
        mpfr_div(intg, tmp, nVal, MPFR_RNDN);
        /* f(N)/2 = ln N/(2N²) */
        mpfr_div(fn, lnN, nSq, MPFR_RNDN);
        mpfr_div_2ui(fn, fn, 1, MPFR_RNDN);
        mpfr_sub(tail, intg, fn, MPFR_RNDN);
        mpfr_const_pi(twopi, MPFR_RNDN);
        mpfr_mul_ui(twopi, twopi, 2, MPFR_RNDN);
        for (int k = 1; k <= kTerms; ++k) {
            /* nPow = N^(−(2k+1))：**直接算幂**（不用递推——递推的初值极易写反，
               本函数 rev3 的初版就踩过 `mpfr_div_ui(nPow, N, 1)` 得到 N/1 的坑） */
            mpfr_ui_pow_ui(nPow, static_cast<unsigned long>(kN), static_cast<unsigned long>(2 * k + 1),
                           MPFR_RNDN);
            mpfr_ui_div(nPow, 1, nPow, MPFR_RNDN);
            /* B_{2k} = (−1)^{k+1}·2·(2k)!·ζ(2k)/(2π)^{2k}（rev6 现算，不再硬编码） */
            mpfr_fac_ui(fact, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            mpfr_mul_ui(fact, fact, 2, MPFR_RNDN);          /* 2·(2k)! */
            mpfr_set_ui(z2k, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            mpfr_zeta(z2k, z2k, MPFR_RNDN);                  /* ζ(2k) */
            mpfr_mul(fact, fact, z2k, MPFR_RNDN);
            mpfr_pow_ui(den, twopi, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            mpfr_div(b2k, fact, den, MPFR_RNDN);
            if ((k % 2) == 0) {
                mpfr_neg(b2k, b2k, MPFR_RNDN);                /* (−1)^{k+1} */
            }
            /* coef = B_{2k}/(2k) */
            mpfr_div_ui(coef, b2k, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            /* harm = H_{2k−1}（rev6 直接求和） */
            mpfr_set_zero(harm, 1);
            for (int j = 1; j <= (2 * k - 1); ++j) {
                mpfr_set_ui(tmp, static_cast<unsigned long>(j), MPFR_RNDN);
                mpfr_ui_div(tmp, 1, tmp, MPFR_RNDN);
                mpfr_add(harm, harm, tmp, MPFR_RNDN);
            }
            /* bracket = 2k·ln N − 2k·H_{2k−1} + (2k−1) */
            mpfr_mul_ui(bracket, lnN, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            mpfr_mul_ui(term, harm, static_cast<unsigned long>(2 * k), MPFR_RNDN);
            mpfr_sub(bracket, bracket, term, MPFR_RNDN);
            mpfr_add_ui(bracket, bracket, static_cast<unsigned long>(2 * k - 1), MPFR_RNDN);
            mpfr_mul(term, coef, nPow, MPFR_RNDN);
            mpfr_mul(term, term, bracket, MPFR_RNDN);
            mpfr_add(tail, tail, term, MPFR_RNDN);
        }
        mpfr_add(sum, sum, tail, MPFR_RNDN);
        mpfr_clears(nVal, nSq, lnN, intg, fn, coef, harm, bracket, term, nPow, tail, nullptr);
        mpfr_clears(b2k, fact, z2k, twopi, den, nullptr);
    }
    mpfr_neg(out, sum, MPFR_RNDN); /* ζ′(2) = −Σ ln n/n² */
    mpfr_clears(sum, lnn, n2, tmp, nullptr);
}

/// Glaisher–Kinkelin 常数 A（MPFR 值）：ln A = (γ + ln(2π) − 6ζ′(2)/π²)/12
void GlaisherMP(mpfr_ptr out)
{
    mpfr_t zp;
    mpfr_t pi;
    mpfr_t euler;
    mpfr_t log2pi;
    mpfr_t num;
    mpfr_t lnA;
    mpfr_inits2(kP, zp, pi, euler, log2pi, num, lnA, nullptr);
    ZetaPrime2MP(zp);
    mpfr_const_pi(pi, MPFR_RNDN);
    mpfr_const_euler(euler, MPFR_RNDN);
    Log2PiMP(log2pi);
    /* num = γ + ln(2π) − 6ζ′(2)/π² */
    mpfr_add(num, euler, log2pi, MPFR_RNDN);
    mpfr_mul_ui(zp, zp, 6, MPFR_RNDN);
    mpfr_div(zp, zp, pi, MPFR_RNDN);
    mpfr_div(zp, zp, pi, MPFR_RNDN);
    mpfr_sub(num, num, zp, MPFR_RNDN);
    mpfr_div_ui(lnA, num, 12, MPFR_RNDN);
    mpfr_exp(out, lnA, MPFR_RNDN);
    mpfr_clears(zp, pi, euler, log2pi, num, lnA, nullptr);
}

/// Glaisher–Kinkelin 常数 A：ln A = (γ + ln(2π) − 6ζ′(2)/π²)/12
double GlaisherRefMP()
{
    mpfr_t a;
    mpfr_init2(a, kP);
    GlaisherMP(a);
    const double d = ToD(a);
    mpfr_clear(a);
    return d;
}

/* ==========================================================================
 * Ci / Ei / E1 的**独立路径**（求积）—— 自检用（rev4）
 * --------------------------------------------------------------------------
 * 动机（负责人 A-043）：Ci / Ei / E1 三条**级数**路径原先**没有任何独立交叉
 * 校验** ⇒ Ci 的 2 倍缩放缺陷（首项写成 −x²/2）能长期潜伏。
 * ⇒ 此处补**求积路径**（MPFR Gauss–Legendre，64 节点）：
 *     Ci(x) = γ + ln x + ∫₀ˣ (cos t − 1)/t dt
 *     Ei(x) = γ + ln x + ∫₀ˣ (eᵗ − 1)/t dt
 *     E1(x) = −γ − ln x + ∫₀ˣ (1 − e^(−u))/u du
 * 三个被积函数在 0 处都是**可去奇点**（极限分别为 0 / 1 / 1）⇒ 求积可直接用。
 * ========================================================================== */

/// 被积函数：(cos t − 1)/t
void CiIntegrandMP(mpfr_srcptr t, mpfr_ptr out)
{
    mpfr_t c;
    mpfr_init2(c, kP);
    mpfr_cos(c, t, MPFR_RNDN);
    mpfr_sub_ui(c, c, 1, MPFR_RNDN);
    mpfr_div(out, c, t, MPFR_RNDN);
    mpfr_clear(c);
}

/// 被积函数：(eᵗ − 1)/t
void EiIntegrandMP(mpfr_srcptr t, mpfr_ptr out)
{
    mpfr_t c;
    mpfr_init2(c, kP);
    mpfr_exp(c, t, MPFR_RNDN);
    mpfr_sub_ui(c, c, 1, MPFR_RNDN);
    mpfr_div(out, c, t, MPFR_RNDN);
    mpfr_clear(c);
}

/// 被积函数：(1 − e^(−u))/u
void E1IntegrandMP(mpfr_srcptr t, mpfr_ptr out)
{
    mpfr_t c;
    mpfr_init2(c, kP);
    mpfr_neg(c, t, MPFR_RNDN);
    mpfr_exp(c, c, MPFR_RNDN);
    mpfr_ui_sub(c, 1, c, MPFR_RNDN);
    mpfr_div(out, c, t, MPFR_RNDN);
    mpfr_clear(c);
}

/// Ci(x) 的求积路径：γ + ln x + ∫₀ˣ (cos t − 1)/t dt
void CiQuadMP(mpfr_ptr out, double x, const GLRule& rule)
{
    mpfr_t q;
    mpfr_t euler;
    mpfr_t lnx;
    mpfr_inits2(kP, q, euler, lnx, nullptr);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_set_d(lnx, x, MPFR_RNDN);
    mpfr_log(lnx, lnx, MPFR_RNDN);
    GLIntegrate0X(CiIntegrandMP, q, x, rule);
    mpfr_add(q, q, lnx, MPFR_RNDN);
    mpfr_add(out, q, euler, MPFR_RNDN);
    mpfr_clears(q, euler, lnx, nullptr);
}

/// Ei(x) 的求积路径：γ + ln x + ∫₀ˣ (eᵗ − 1)/t dt
void EiQuadMP(mpfr_ptr out, double x, const GLRule& rule)
{
    mpfr_t q;
    mpfr_t euler;
    mpfr_t lnx;
    mpfr_inits2(kP, q, euler, lnx, nullptr);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_set_d(lnx, x, MPFR_RNDN);
    mpfr_log(lnx, lnx, MPFR_RNDN);
    GLIntegrate0X(EiIntegrandMP, q, x, rule);
    mpfr_add(q, q, lnx, MPFR_RNDN);
    mpfr_add(out, q, euler, MPFR_RNDN);
    mpfr_clears(q, euler, lnx, nullptr);
}

/// E1(x) 的求积路径：−γ − ln x + ∫₀ˣ (1 − e^(−u))/u du
void E1QuadMP(mpfr_ptr out, double x, const GLRule& rule)
{
    mpfr_t q;
    mpfr_t euler;
    mpfr_t lnx;
    mpfr_inits2(kP, q, euler, lnx, nullptr);
    mpfr_const_euler(euler, MPFR_RNDN);
    mpfr_set_d(lnx, x, MPFR_RNDN);
    mpfr_log(lnx, lnx, MPFR_RNDN);
    GLIntegrate0X(E1IntegrandMP, q, x, rule);
    mpfr_sub(q, q, lnx, MPFR_RNDN);
    mpfr_sub(out, q, euler, MPFR_RNDN);
    mpfr_clears(q, euler, lnx, nullptr);
}

/* ==========================================================================
 * 参照自身的可信度自检（内部交叉对账）
 * ========================================================================== */

/// Bessel J 的一般阶**级数路径**（自检时与 mpfr_jn 对账用）
void JSeriesMP(mpfr_ptr out, double nu, double x);

/// 自检项数上限
constexpr int kSelfCheckItems = 12;

/// 自检的**逐项**上限（按各项自己的数值机制给定，**不是**统一的一个数）
/// @note **为什么必须逐项给阈**：不同项的误差上限由**不同的数值机制**决定：
///   - 两侧都是 **MPFR 精确路径**（级数 vs MPFR 内建、vs 闭式）⇒ 上限在 1e−40 量级；
///   - 一侧是 **GL(32) 定义式求积**（Carlson 族：RF/RD/RJ）⇒ 被积函数有端点代数奇性
///     ⇒ GL 按**代数速度**收敛 ⇒ 相对精度只到 ~1e−16（实测 4.5e−17）；
///   - 一侧是**公开的 28 位十进制串**（Glaisher）⇒ 上限由那 28 位决定（~1e−28）。
///   ⇒ 统一成一个阈，要么过松（放过真缺陷）要么过紧（被噪声打断）。
constexpr double kTolPure = 1.0e-40;     /* 两侧都是 MPFR 精确路径 */
constexpr double kTolQuad = 1.0e-15;     /* 含 GL(32) 定义式求积路径 */
constexpr double kTolDecimal = 1.0e-26;  /* 对公开十进制串（28 位有效数字） */

/// 自检：把各条参照路径互相对账，**逐项**返回最大相对差
/// @param[out] out  逐项结果（容量 maxItems）
/// @param[in]  maxItems 容量
/// @return 实际项数
int SelfCheck(xmrefadv::XmRefSelfCheckItem* out, int maxItems)
{
    xmrefadv::XmRefSelfCheckItem items[kSelfCheckItems];
    int n = 0;
    /* ① 0F1 级数路径 vs mpfr_jn（整数阶） */
    {
        double d = 0.0;
        const double xs[3] = {0.5, 3.0, 17.0};
        const double nus[4] = {0.0, 1.0, 2.0, 5.0};
        for (double x : xs) {
            for (double nu : nus) {
                mpfr_t a;
                mpfr_t b;
                mpfr_init2(a, kP);
                mpfr_init2(b, kP);
                JSeriesMP(a, nu, x);
                JMP(b, nu, x);
                d = MaxNaNAware(d, RelDiffMP(a, b));
                mpfr_clear(a);
                mpfr_clear(b);
            }
        }
        items[n].label = "01 0F1-series-vs-mpfr_jn";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ② Euler 变换级数 ζ vs mpfr_zeta（实 s，σ > 0） */
    {
        double d = 0.0;
        const double ss[3] = {0.5, 2.0, 10.0};
        for (double s : ss) {
            mpfr_t a;
            mpfr_t aim;
            mpfr_t b;
            mpfr_init2(a, kP);
            mpfr_init2(aim, kP);
            mpfr_init2(b, kP);
            ZetaComplexMP(a, aim, s, 0.0);
            ZetaRealMP(b, s);
            d = MaxNaNAware(d, RelDiffMP(a, b));
            mpfr_clear(a);
            mpfr_clear(aim);
            mpfr_clear(b);
        }
        items[n].label = "02 zeta-euler-vs-mpfr_zeta";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ③ Appell 级数 Π vs Carlson–Legendre 恒等式 K+(n/3)·RJ */
    {
        double d = 0.0;
        mpfr_t a;
        mpfr_t b;
        mpfr_t kk;
        mpfr_t rj;
        mpfr_inits2(kP, a, b, kk, rj, nullptr);
        EllipticPiMP(a, 0.5, 0.3);
        EllipticKMP(kk, 0.3);
        CarlsonRJMP(rj, 0.0, 0.7, 1.0, 0.5);
        mpfr_mul_d(rj, rj, 0.5 / 3.0, MPFR_RNDN);
        mpfr_add(b, kk, rj, MPFR_RNDN);
        d = MaxNaNAware(d, RelDiffMP(a, b));
        mpfr_clears(a, b, kk, rj, nullptr);
        items[n].label = "03 Pi-appell-vs-rj-single";
        items[n].relDiff = d;
        items[n].tol = kTolQuad;
        ++n;
    }
    /* ④ Carlson 归一化自洽：RF(1,1,1)=RD(1,1,1)=RJ(1,1,1,1)=1 */
    {
        double d = 0.0;
        mpfr_t v;
        mpfr_init2(v, kP);
        CarlsonRFMP(v, 1.0, 1.0, 1.0);
        d = MaxNaNAware(d, RelDiff(ToD(v), 1.0));
        CarlsonRDMP(v, 1.0, 1.0, 1.0);
        d = MaxNaNAware(d, RelDiff(ToD(v), 1.0));
        CarlsonRJMP(v, 1.0, 1.0, 1.0, 1.0);
        d = MaxNaNAware(d, RelDiff(ToD(v), 1.0));
        mpfr_clear(v);
        items[n].label = "04 carlson-normalization";
        items[n].relDiff = d;
        items[n].tol = kTolQuad;
        ++n;
    }
    /* ⑤ Glaisher 常量 vs 公开十进制值（28 位有效数字） */
    {
        double d = 0.0;
        mpfr_t known;
        mpfr_t calc;
        mpfr_init2(known, kP);
        mpfr_init2(calc, kP);
        mpfr_set_str(known, "1.282427129100622636875342569", 10, MPFR_RNDN);
        ZetaPrime2MP(calc);
        mpfr_t pi;
        mpfr_t euler;
        mpfr_t log2pi;
        mpfr_t num;
        mpfr_t lnA;
        mpfr_inits2(kP, pi, euler, log2pi, num, lnA, nullptr);
        mpfr_const_pi(pi, MPFR_RNDN);
        mpfr_const_euler(euler, MPFR_RNDN);
        Log2PiMP(log2pi);
        mpfr_add(num, euler, log2pi, MPFR_RNDN);
        mpfr_mul_ui(calc, calc, 6, MPFR_RNDN);
        mpfr_div(calc, calc, pi, MPFR_RNDN);
        mpfr_div(calc, calc, pi, MPFR_RNDN);
        mpfr_sub(num, num, calc, MPFR_RNDN);
        mpfr_div_ui(lnA, num, 12, MPFR_RNDN);
        mpfr_exp(calc, lnA, MPFR_RNDN);
        d = MaxNaNAware(d, RelDiffMP(known, calc));
        mpfr_clears(pi, euler, log2pi, num, lnA, nullptr);
        mpfr_clears(known, calc, nullptr);
        items[n].label = "05 glaisher-vs-decimal";
        items[n].relDiff = d;
        items[n].tol = kTolDecimal;
        ++n;
    }
    /* ⑥ Y_{1/2} 闭式：Y_{1/2}(x) = −√(2/(πx))·cos x */
    {
        double d = 0.0;
        mpfr_t a;
        mpfr_t b;
        mpfr_init2(a, kP);
        mpfr_init2(b, kP);
        YMP(a, 0.5, 2.5);
        {
            mpfr_t pi;
            mpfr_t x;
            mpfr_t t;
            mpfr_inits2(kP, pi, x, t, nullptr);
            mpfr_const_pi(pi, MPFR_RNDN);
            mpfr_set_d(x, 2.5, MPFR_RNDN);
            mpfr_ui_div(t, 2, pi, MPFR_RNDN); /* 2/π */
            mpfr_div(t, t, x, MPFR_RNDN);     /* 2/(πx) */
            mpfr_sqrt(t, t, MPFR_RNDN);
            mpfr_cos(x, x, MPFR_RNDN);
            mpfr_mul(t, t, x, MPFR_RNDN);
            mpfr_neg(t, t, MPFR_RNDN);
            mpfr_set(b, t, MPFR_RNDN);
            mpfr_clears(pi, x, t, nullptr);
        }
        d = MaxNaNAware(d, RelDiffMP(a, b));
        mpfr_clears(a, b, nullptr);
        items[n].label = "06 Y-half-closed-form";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ⑦ Ci / Ei / E1：**级数路径 vs 求积路径**（负责人 A-043 要求的新增覆盖）
     *   —— 这三条级数路径原先**没有任何**独立交叉校验 ⇒ Ci 的 2 倍缩放缺陷
     *      （首项写成 −x²/2）能长期潜伏；现补 MPFR Gauss–Legendre 求积路径。 */
    {
        double d = 0.0;
        const GLRule rule(64);
        const double xs[4] = {0.5, 2.0, 10.0, 40.0};
        for (double x : xs) {
            mpfr_t a;
            mpfr_t b;
            mpfr_init2(a, kP);
            mpfr_init2(b, kP);
            CiSeriesMP(a, x);
            CiQuadMP(b, x, rule);
            d = MaxNaNAware(d, RelDiffMP(a, b));
            EiSeriesMP(a, x);
            EiQuadMP(b, x, rule);
            d = MaxNaNAware(d, RelDiffMP(a, b));
            E1SeriesMP(a, x);
            E1QuadMP(b, x, rule);
            d = MaxNaNAware(d, RelDiffMP(a, b));
            mpfr_clear(a);
            mpfr_clear(b);
        }
        items[n].label = "07 CiEiE1-series-vs-quad";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ⑧ Π(n, 0) vs **闭式** π/(2√(1−n))（rev7 新增；直击本次修掉的判据侧缺陷）
     *   —— 旧的自检第 ③ 项只取 (n=0.5, m=0.3) **一个点**、**不含 m = 0**
     *      ⇒ "m 分量归零即退出"的缺陷在自检里完全不可见 ⇒ 长期潜伏。 */
    {
        double d = 0.0;
        const double ns[4] = {0.25, 0.5, 0.75, 0.9};
        for (double nn : ns) {
            mpfr_t a;
            mpfr_t b;
            mpfr_t s;
            mpfr_inits2(kP, a, b, s, nullptr);
            EllipticPiMP(a, nn, 0.0);
            /* 闭式：π/(2·√(1−n)) */
            mpfr_set_ui(b, 1, MPFR_RNDN);
            mpfr_sub_d(b, b, nn, MPFR_RNDN);
            mpfr_sqrt(b, b, MPFR_RNDN);
            mpfr_const_pi(s, MPFR_RNDN);
            mpfr_div_2ui(s, s, 1, MPFR_RNDN);
            mpfr_div(s, s, b, MPFR_RNDN);
            d = MaxNaNAware(d, RelDiffMP(a, s));
            mpfr_clears(a, b, s, nullptr);
        }
        items[n].label = "08 Pi(n,0)-vs-closed-form";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ⑨ Appell 级数 Π(n,m) vs Carlson RJ 恒等式：**n ∈ [0,1) × m 网格**
     *   （rev7 新增；把旧第 ③ 项的单点扩成网格，**含 m = 0**）。
     *   —— 这条同时是 RJ 路径自身的归一化自检（若 n/3 因子或 RJ 归一化错了，
     *      它会在这里现形，而不是等到被测侧出错才现形）。 */
    {
        double d = 0.0;
        const double ns[4] = {0.0, 0.25, 0.6, 0.9};
        const double ms[4] = {0.0, 0.125, 0.3, 0.75};
        for (double nn : ns) {
            for (double m : ms) {
                mpfr_t a;
                mpfr_t b;
                mpfr_t kk;
                mpfr_t rj;
                mpfr_inits2(kP, a, b, kk, rj, nullptr);
                EllipticPiMP(a, nn, m);
                EllipticKMP(kk, m);
                CarlsonRJMP(rj, 0.0, 1.0 - m, 1.0, 1.0 - nn);
                mpfr_mul_d(rj, rj, nn / 3.0, MPFR_RNDN);
                mpfr_add(b, kk, rj, MPFR_RNDN);
                d = MaxNaNAware(d, RelDiffMP(a, b));
                mpfr_clears(a, b, kk, rj, nullptr);
            }
        }
        items[n].label = "09 Pi-appell-vs-rj-grid";
        items[n].relDiff = d;
        items[n].tol = kTolQuad;
        ++n;
    }
    /* ⑩ Y 的 **Schläfli 积分路径 vs mpfr_yn**（整数阶；rev10 新增）
     *   —— 这条把"积分路径的公式本身"钉在 MPFR 的独立实现上 ⇒ 积分路径写错
     *      （系数错、符号错、截断错）会在这里现形，而不是等到对账时误判被测侧。 */
    {
        double d = 0.0;
        const double xs[6] = {1.0e-8, 1.0e-3, 0.5, 1.0, 2.0, 3.0};
        const double nus[4] = {0.0, 1.0, 2.0, 3.0};
        for (double xx : xs) {
            for (double nu : nus) {
                mpfr_t a;
                mpfr_t b;
                mpfr_inits2(kP, a, b, nullptr);
                YSchlaefliMP(a, nu, xx);
                YMPInt(b, nu, xx);
                d = MaxNaNAware(d, RelDiffMP(a, b));
                mpfr_clears(a, b, nullptr);
            }
        }
        items[n].label = "10 Y-schlaefli-vs-mpfr_yn";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ⑪ Y 的 **Hankel 渐近路径 vs mpfr_yn**（整数阶；rev10 新增） */
    {
        double d = 0.0;
        const double xs[4] = {60.0, 100.0, 400.0, 1000.0};
        const double nus[4] = {0.0, 1.0, 2.0, 3.0};
        for (double xx : xs) {
            for (double nu : nus) {
                mpfr_t a;
                mpfr_t b;
                mpfr_inits2(kP, a, b, nullptr);
                YHankelAsymMP(a, nu, xx);
                YMPInt(b, nu, xx);
                d = MaxNaNAware(d, RelDiffMP(a, b));
                mpfr_clears(a, b, nullptr);
            }
        }
        items[n].label = "11 Y-hankel-asym-vs-mpfr_yn";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    /* ⑫ Y 的 **三条路径互相对账**（一般阶；rev10 新增）
     *   —— 积分 vs 反射（小 x 区）与 渐近 vs 反射（大 x 区）⇒ 任一条路径的
     *      ν-依赖写错（例如把 ψ(k+ν+1) 写成 ψ(k+1)）都会被对方抓住。 */
    {
        double d = 0.0;
        const double nus[6] = {1.0e-3, -1.0e-3, 0.1, -0.1, 0.7, -0.7};
        const double xsSmall[4] = {1.0e-8, 1.0e-3, 0.5, 2.0};
        const double xsBig[3] = {60.0, 100.0, 1000.0};
        for (double nu : nus) {
            for (double xx : xsSmall) {
                mpfr_t a;
                mpfr_t b;
                mpfr_inits2(kP, a, b, nullptr);
                YSchlaefliMP(a, nu, xx);
                YMPReflect(b, nu, xx);
                d = MaxNaNAware(d, RelDiffMP(a, b));
                mpfr_clears(a, b, nullptr);
            }
            for (double xx : xsBig) {
                mpfr_t a;
                mpfr_t b;
                mpfr_inits2(kP, a, b, nullptr);
                YHankelAsymMP(a, nu, xx);
                YMPReflect(b, nu, xx);
                d = MaxNaNAware(d, RelDiffMP(a, b));
                mpfr_clears(a, b, nullptr);
            }
        }
        items[n].label = "12 Y-three-paths-cross-check";
        items[n].relDiff = d;
        items[n].tol = kTolPure;
        ++n;
    }
    int m = 0;
    for (int i = 0; i < n; ++i) {
        if (m >= maxItems) {
            break;
        }
        out[m] = items[i];
        ++m;
    }
    return m;
}

} /* namespace */

namespace xmrefadv {

/// Bessel J_ν(x) 的参照
double BesselJRef(double nu, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Bessel.h 的 `@retval XM_DOMAIN` 写明
     *   「x < 0 且 ν 非整数（非实值）」⇒ 该点上 J_ν 取复值 ⇒ 无实值可对。
     *   （整数阶的负 x 由奇偶关系给出**实值** ⇒ 不在守卫范围内。） */
    if ((x < 0.0) && !IsInt(nu)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    JMP(v, nu, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 参照侧的"阶是否为整数"判定
int IsIntOrder(double nu)
{
    return IsInt(nu) ? 1 : 0;
}

/// Bessel Y_ν(x) 的参照
double BesselYRef(double nu, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Bessel.h 的 `@retval XM_DOMAIN` 写明
     *   「x ≤ 0（实轴上 Y_ν 只对 x > 0 有定义；Y_0(0) = −∞ 是极限）」。
     *   形态：x = 0 ⇒ −∞（Y_ν(x) ~ −Γ(|ν|)x^{−|ν|}/π，**发散**）；
     *         x < 0 ⇒ NaN（实轴外，取复值）。 */
    if (x < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (x == 0.0) {
        return -std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    YMP(v, nu, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Bessel Y_ν(x) 的**反射路径相消放大因子** κ
double BesselYCondFactor(double nu, double x)
{
    mpfr_t piv;
    mpfr_t cs;
    mpfr_t jpos;
    mpfr_t jneg;
    mpfr_t num;
    mpfr_t sum;
    mpfr_t ratio;
    mpfr_inits2(kP, piv, cs, jpos, jneg, num, sum, ratio, nullptr);
    mpfr_const_pi(piv, MPFR_RNDN);
    mpfr_mul_d(piv, piv, nu, MPFR_RNDN);
    mpfr_cos(cs, piv, MPFR_RNDN);
    JMP(jpos, nu, x);
    JMP(jneg, -nu, x);
    mpfr_mul(cs, cs, jpos, MPFR_RNDN); /* cs = cos(πν)·J_ν */
    mpfr_sub(num, cs, jneg, MPFR_RNDN); /* num = cos(πν)·J_ν − J_{−ν} */
    mpfr_abs(sum, cs, MPFR_RNDN);
    mpfr_abs(jneg, jneg, MPFR_RNDN);
    mpfr_add(sum, sum, jneg, MPFR_RNDN);
    mpfr_abs(num, num, MPFR_RNDN);
    if (mpfr_zero_p(num)) {
        mpfr_set_inf(ratio, 1);
    } else {
        mpfr_div(ratio, sum, num, MPFR_RNDN);
    }
    const double d = ToD(ratio);
    mpfr_clears(piv, cs, jpos, jneg, num, sum, ratio, nullptr);
    return d;
}

/// Bessel I_ν(x) 的参照
double BesselIRef(double nu, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Bessel.h 的 `@retval XM_DOMAIN` 写明
     *   「x < 0 且 ν 非整数（非实值）」⇒ 该点上 I_ν 取复值 ⇒ 无实值可对。 */
    if ((x < 0.0) && !IsInt(nu)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    IMP(v, nu, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Bessel K_ν(x) 的参照
double BesselKRef(double nu, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Bessel.h 的 `@retval XM_DOMAIN` 写明
     *   「x ≤ 0（实轴上 K_ν 只对 x > 0 有定义）」。
     *   形态：x = 0 ⇒ +∞（K_ν(x) ~ Γ(|ν|)·x^{−|ν|}/2，**发散**）；
     *         x < 0 ⇒ NaN（实轴外，取复值）。 */
    if (x < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (x == 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    KMP(v, nu, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 超几何 1F1(a;b;x) 的参照
double Hyp1F1Ref(double a, double b, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Hypergeometric.h 的 `@retval XM_DOMAIN` 写明
     *   「b 为 0 或负整数（分母出现零）」⇒ 1F1 在该点上**无定义**。
     *   **实测的旧行为**：b = 0 时参照给 1.0、b = −1 时给 0.0 —— 那是级数**在极点
     *   处提前截断**的产物（既不是 1F1 的值，也不是任何极限）⇒ **静默给错值**
     *   形态 ⇒ 不守卫的话，对账会拿这些"错值"当参照去比 ⇒ 判据失真。 */
    if (IsNonPositiveInt(b)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    mpfr_t ma;
    mpfr_t mb;
    mpfr_t mx;
    mpfr_t v;
    mpfr_inits2(kP, ma, mb, mx, v, nullptr);
    mpfr_set_d(ma, a, MPFR_RNDN);
    mpfr_set_d(mb, b, MPFR_RNDN);
    mpfr_set_d(mx, x, MPFR_RNDN);
    Hyp1F1Series(ma, mb, mx, v);
    const double d = ToD(v);
    mpfr_clears(ma, mb, mx, v, nullptr);
    return d;
}

/// 超几何 2F1(a,b;c;x) 的参照（|x| < 1）
double Hyp2F1Ref(double a, double b, double c, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Hypergeometric.h 的 `@retval XM_DOMAIN` 写明
     *   「c 为 0 或负整数；或 x = 1 且 c − a − b ≤ 0（发散）」。
     *   **实测的旧行为**：c = 0 时参照给 1.0、c = −1 时给 0.5 —— 同样是级数在极点
     *   处提前截断的产物 ⇒ **静默给错值**。 */
    if (IsNonPositiveInt(c)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if ((x == 1.0) && ((c - a - b) <= 0.0)) {
        /* x = 1 且 c − a − b ≤ 0 ⇒ 级数发散（Gauss 求和公式的适用条件不满足）
         * ⇒ 发散方向为 +∞（系数全正、增长不可控）*/
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t ma;
    mpfr_t mb;
    mpfr_t mc;
    mpfr_t mx;
    mpfr_t v;
    mpfr_inits2(kP, ma, mb, mc, mx, v, nullptr);
    mpfr_set_d(ma, a, MPFR_RNDN);
    mpfr_set_d(mb, b, MPFR_RNDN);
    mpfr_set_d(mc, c, MPFR_RNDN);
    mpfr_set_d(mx, x, MPFR_RNDN);
    Hyp2F1Series(ma, mb, mc, mx, v);
    const double d = ToD(v);
    mpfr_clears(ma, mb, mc, mx, v, nullptr);
    return d;
}

/// 超几何 2F2(a,b;c,d;x) 的参照
double Hyp2F2Ref(double a, double b, double c, double d, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 Hypergeometric.h 的 `@retval XM_DOMAIN` 写明
     *   「c 或 d 为 0 或负整数」⇒ 2F2 在该点上**无定义**。
     *   **实测的旧行为**：c = 0 与 d = 0 时参照都给 1.0 ⇒ **静默给错值**。 */
    if (IsNonPositiveInt(c) || IsNonPositiveInt(d)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    mpfr_t ma;
    mpfr_t mb;
    mpfr_t mc;
    mpfr_t md;
    mpfr_t mx;
    mpfr_t v;
    mpfr_inits2(kP, ma, mb, mc, md, mx, v, nullptr);
    mpfr_set_d(ma, a, MPFR_RNDN);
    mpfr_set_d(mb, b, MPFR_RNDN);
    mpfr_set_d(mc, c, MPFR_RNDN);
    mpfr_set_d(md, d, MPFR_RNDN);
    mpfr_set_d(mx, x, MPFR_RNDN);
    Hyp2F2Series(ma, mb, mc, md, mx, v);
    const double r = ToD(v);
    mpfr_clears(ma, mb, mc, md, mx, v, nullptr);
    return r;
}

/// 完全椭圆积分 K(m) 的参照
double EllipticKRef(double m)
{
    /* ★ **奇异守卫（rev12）**：公共头 Elliptic.h 的 `@retval XM_DOMAIN` 写明
     *   「m ≥ 1（m = 1 时 K 发散）」⇒ K 在 m = 1 处**不存在**。
     *   **实测的旧行为**：m = 1 时参照给 8.1245117941157972 —— 那是 2F1 级数在
     *   边界上的残值（既不是 K(1)，也不是任何有意义的极限）⇒ **静默给错值**。
     *   形态：m = 1 ⇒ +∞（定义式积分在 θ = π/2 处**对数发散**）；
     *         m > 1 ⇒ NaN（实域之外，取复值）。 */
    if (m > 1.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (m == 1.0) {
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    EllipticKMP(v, m);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 完全椭圆积分 E(m) 的参照
double EllipticERef(double m)
{
    /* ★ **奇异守卫（rev12）**：公共头 Elliptic.h 写明「m ≤ 1」**在定义域内**
     *   （只有 m > 1 才是 XM_DOMAIN）⇒ E(1) 是**有定义的极限值**：
     *   E(1) = ∫₀^{π/2} √(1−sin²θ) dθ = ∫₀^{π/2} cosθ dθ = **1**（精确）。
     *   **实测的旧行为**：m = 1 时参照给 1.0000006250009765（相对误差 6.25e−7）
     *   —— 那是级数在边界上的收敛残差 ⇒ **静默给错值**（被测实现给的是精确 1.0）。
     *   m > 1 ⇒ NaN（实域之外，取复值）。 */
    if (m > 1.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (m == 1.0) {
        return 1.0;
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    EllipticEMP(v, m);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 完全椭圆积分 Π(n,m) 的参照
double EllipticPiRef(double n, double m)
{
    /* ★ **奇异守卫（rev12）**：公共头 Elliptic.h 写明「n = 0 时退化为 K(m)；
     *   **n ≥ 1 时发散**」，`@retval XM_DOMAIN` 为「m ≥ 1，或 n ≥ 1」。
     *   **实测的旧行为**：n = 1、m = 1 时参照给 21629923.284047298；n = 1、m = 0.5
     *   时给 11765.409625859356 —— 两者都是 Appell 级数在极点处的残值 ⇒
     *   **静默给错值**。
     *   形态（按公共头的定义式 Π(n,m) = ∫₀^{π/2} dθ/((1−n sin²θ)·√(1−m sin²θ))）：
     *   ① n = 1 ⇒ 被积函数在 θ = π/2 处 ~ 1/(π/2−θ)² ⇒ **发散** ⇒ +∞
     *      （**注意：与 m 无关**——n = 1 且 m < 1 时同样发散）；
     *   ② n > 1 ⇒ 被积函数在**内点** θ₀ = arcsin(1/√n) 处有极点 ⇒ 不是普通实积分
     *      （两侧一正一负）⇒ 无实值 ⇒ NaN；
     *   ③ m = 1 ⇒ K 型发散 ⇒ +∞；m > 1 ⇒ NaN（实域之外）。 */
    if ((m > 1.0) || (n > 1.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if ((m == 1.0) || (n == 1.0)) {
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    EllipticPiMP(v, n, m);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Carlson 对称形式 RF(x,y,z) 的参照
double CarlsonRFRef(double x, double y, double z)
{
    mpfr_t v;
    mpfr_init2(v, kP);
    CarlsonRFMP(v, x, y, z);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Carlson 对称形式 RD(x,y,z) 的参照
double CarlsonRDRef(double x, double y, double z)
{
    mpfr_t v;
    mpfr_init2(v, kP);
    CarlsonRDMP(v, x, y, z);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Carlson 对称形式 RJ(x,y,z,p) 的参照
double CarlsonRJRef(double x, double y, double z, double p)
{
    /* ★ **奇异守卫（rev12）**：公共头 Elliptic.h 的 `@retval XM_DOMAIN` 写明
     *   「… 或 p ≤ 0」⇒ RJ 在 p = 0 处**不存在**。
     *   **实测的旧行为**：p = 0 时参照给 11.571907772842852 —— 那是定义式求积在
     *   端点的截断残值 ⇒ **静默给错值**。
     *   形态：p = 0 ⇒ +∞（定义式 (3/2)∫dt/((t+p)·√(...)) 在 t → ∞ 处 ~ 1/t
     *         ⇒ **对数发散**）；p < 0 ⇒ 积分路径上有极点 ⇒ NaN。 */
    if (p < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (p == 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    CarlsonRJMP(v, x, y, z, p);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 指数积分 Ei(x) 的参照
double EiRef(double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 ExponentialIntegral.h 的 `@retval XM_DOMAIN`
     *   写明「x = 0（对数奇点，Ei(0) 无定义）」⇒ Ei(0) = −∞（**对数发散**）。
     *   旧行为是"碰巧"非有限（x = 0 落进 E1 级数分支 ⇒ ln(0) = −∞ ⇒ 取负号）
     *   ⇒ 现改为**显式**守卫，把"非有限"从副作用变成契约。 */
    if (x == 0.0) {
        return -std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    if (x > 0.0) {
        EiSeriesMP(v, x);
    } else {
        E1SeriesMP(v, -x);
        mpfr_neg(v, v, MPFR_RNDN);
    }
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 指数积分 E1(x) 的参照
double E1Ref(double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 ExponentialIntegral.h 写明「x > 0」；
     *   `@retval XM_DOMAIN` 为「x ≤ 0」⇒ E1(0) = +∞（**对数发散**）。 */
    if (x == 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    E1SeriesMP(v, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 正弦积分 Si(x) 的参照
double SiRef(double x)
{
    mpfr_t v;
    mpfr_init2(v, kP);
    SiSeriesMP(v, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// 余弦积分 Ci(x) 的参照
double CiRef(double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 ExponentialIntegral.h 写明「x > 0」；
     *   `@retval XM_DOMAIN` 为「x ≤ 0」⇒ Ci(0) = −∞（**对数发散**）。 */
    if (x == 0.0) {
        return -std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    CiSeriesMP(v, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Fresnel 正弦积分 S(x) 的参照
double FresnelSRef(double x)
{
    mpfr_t v;
    mpfr_init2(v, kP);
    FresnelSSeriesMP(v, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Fresnel 余弦积分 C(x) 的参照
double FresnelCRef(double x)
{
    mpfr_t v;
    mpfr_init2(v, kP);
    FresnelCSeriesMP(v, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Riemann ζ(s) 的参照
double ZetaRef(double s)
{
    /* ★ **奇异守卫（rev12）**：公共头 Zeta.h 的 `@retval XM_DOMAIN` 写明
     *   「s = 1（**极点**，值不存在）」⇒ ζ(1) = +∞（**单极点**）。
     *   旧行为是"碰巧"非有限 ⇒ 现改为**显式**守卫。 */
    if (s == 1.0) {
        return std::numeric_limits<double>::infinity();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    ZetaRealMP(v, s);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Dirichlet η(s) 的参照
double EtaRef(double s)
{
    if (s == 1.0) {
        mpfr_t v;
        mpfr_init2(v, kP);
        mpfr_const_log2(v, MPFR_RNDN);
        const double d = ToD(v);
        mpfr_clear(v);
        return d;
    }
    mpfr_t z;
    mpfr_t p;
    mpfr_t f;
    mpfr_t ln2;
    mpfr_inits2(kP, z, p, f, ln2, nullptr);
    ZetaRealMP(z, s);
    mpfr_const_log2(ln2, MPFR_RNDN);
    mpfr_set_d(p, 1.0 - s, MPFR_RNDN);
    mpfr_mul(p, p, ln2, MPFR_RNDN);   /* (1−s)·ln2 */
    mpfr_exp(p, p, MPFR_RNDN);        /* 2^{1−s} */
    mpfr_ui_sub(f, 1, p, MPFR_RNDN);  /* 1 − 2^{1−s} */
    mpfr_mul(f, f, z, MPFR_RNDN);
    const double d = ToD(f);
    mpfr_clears(z, p, f, ln2, nullptr);
    return d;
}

/// Riemann–Siegel Z(t) 的参照（Hasse 级数 + 复数 logΓ）
double RiemannSiegelZRef(double t)
{
    mpfr_t zr;
    mpfr_t zi;
    mpfr_init2(zr, kP);
    mpfr_init2(zi, kP);
    ZetaComplexMP(zr, zi, 0.5, t);
    const double theta = ThetaComplexMP(t);
    const double ct = std::cos(theta);
    const double st = std::sin(theta);
    const double re = mpfr_get_d(zr, MPFR_RNDN);
    const double im = mpfr_get_d(zi, MPFR_RNDN);
    mpfr_clears(zr, zi, nullptr);
    return (ct * re) - (st * im);
}

/// Lambert W 的参照（branch：0 = 主支，−1 = −1 分支）
double LambertWRef(int branch, double x)
{
    /* ★ **奇异守卫（rev12）**：公共头 LambertW.h 的 `@retval XM_DOMAIN` 写明
     *   「x < −1/e；或分支为 W₋₁ 且 x ≥ 0」⇒ 这两处**没有实值**（不是"趋于无穷"）。
     *   **实测的旧行为**：W₀(−1) 给 −∞（把"无实解"写成了"趋于无穷"）；
     *   W₋₁(−1) 给 941.46183106453884（Newton 迭代在无实解处**游走**，给出
     *   一个完全无关的有限数）⇒ 两者都是**静默给错值**。
     *   形态：一律 NaN（"无实值"与"发散"是两回事 ⇒ 不用 ±∞ 表达）。 */
    const double kNegInvE = -0.36787944117144232159552377016146086744581113103177;
    if (x < kNegInvE) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if ((branch != 0) && (x >= 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    LambertWMP(v, branch, x);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// π 的参照
double ConstPiRef()
{
    mpfr_t v;
    mpfr_init2(v, kP);
    mpfr_const_pi(v, MPFR_RNDN);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// e 的参照
double ConstERef()
{
    mpfr_t v;
    mpfr_init2(v, kP);
    mpfr_set_ui(v, 1, MPFR_RNDN);
    mpfr_exp(v, v, MPFR_RNDN);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Euler–Mascheroni 常数 γ 的参照
double ConstEulerRef()
{
    mpfr_t v;
    mpfr_init2(v, kP);
    mpfr_const_euler(v, MPFR_RNDN);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Catalan 常数 G 的参照
double ConstCatalanRef()
{
    mpfr_t v;
    mpfr_init2(v, kP);
    mpfr_const_catalan(v, MPFR_RNDN);
    const double d = ToD(v);
    mpfr_clear(v);
    return d;
}

/// Glaisher–Kinkelin 常数 A 的参照
double ConstGlaisherRef()
{
    return GlaisherRefMP();
}

/// 常量真值的 MPFR 值（现算）
/// @param[out] v 目标
/// @param[in] which 常量编号
/// @return 是否成功
bool ConstValueMP(mpfr_ptr v, int which)
{
    switch (which) {
        case XM_REFC_PI:
            mpfr_const_pi(v, MPFR_RNDN);
            return true;
        case XM_REFC_E:
            mpfr_set_ui(v, 1, MPFR_RNDN);
            mpfr_exp(v, v, MPFR_RNDN);
            return true;
        case XM_REFC_EULER:
            mpfr_const_euler(v, MPFR_RNDN);
            return true;
        case XM_REFC_CATALAN:
            mpfr_const_catalan(v, MPFR_RNDN);
            return true;
        case XM_REFC_GLAISHER:
            GlaisherMP(v);
            return true;
        default:
            return false;
    }
}

/// 常量真值的十进制串（MPFR **现算**）
int ConstDigits(int which, char* buf, size_t cap, int decimals)
{
    if ((buf == nullptr) || (cap < 2u) || (decimals < 1) || (decimals > 400)) {
        return 0;
    }
    mpfr_t v;
    mpfr_init2(v, kP);
    if (!ConstValueMP(v, which)) {
        mpfr_clear(v);
        return 0;
    }
    /* MPFR 的 "%f"：precision = 小数点后的位数（与 C 的 %f 同义） */
    char fmt[16];
    std::snprintf(fmt, sizeof fmt, "%%.%dRf", decimals);
    const int n = mpfr_snprintf(buf, cap, fmt, v);
    mpfr_clear(v);
    return (n < 0) ? 0 : n;
}

/// 常量十进制串的**数值**核对（rev5）
/// @param[in]  which      常量编号
/// @param[in]  digits     库内十进制串
/// @param[out] maxAbsDiff 与 MPFR 真值的绝对差（double 口径）
/// @param[out] decimals   串里的小数位数
/// @return 1 = 合格（|差| ≤ 10^(−decimals)，即串正确到所印的那一位）；0 = 不合格
/// @note **为什么不用"逐字符一致"**：库内的串按**截断**印出（Constants.cpp 的
///       盒式头 R1：由离线脚本算出的十进制串），而 MPFR 的 `%.<d>Rf` 是
///       **四舍五入** ⇒ 两者的**末位必然不同**（实测：π 在第 60 位差 1、
///       e 在第 60 位差 1）⇒ "逐字符比对"在这个口径下**不可满足**。
///       改成**数值口径**：把库内串解析成 MPFR 值，与现算真值比，
///       容差 = 10^(−小数位数)（截断/舍入的最大误差）—— 这才是
///       "串正确到第 D 位小数"的严格含义，且**不放松任何一位**。
int ConstDigitsCheck(int which, const char* digits, double* maxAbsDiff, int* decimals)
{
    if ((digits == nullptr) || (maxAbsDiff == nullptr) || (decimals == nullptr)) {
        return 0;
    }
    int dec = 0;
    bool seenDot = false;
    for (const char* p = digits; (*p != '\0'); ++p) {
        if (*p == '.') {
            seenDot = true;
            continue;
        }
        if (seenDot && ((*p >= '0') && (*p <= '9'))) {
            ++dec;
        }
    }
    *decimals = dec;
    if (dec < 1) {
        return 0;
    }
    mpfr_t v;
    mpfr_t parsed;
    mpfr_t diff;
    mpfr_t tol;
    mpfr_init2(v, kP);
    mpfr_init2(parsed, kP);
    mpfr_init2(diff, kP);
    mpfr_init2(tol, kP);
    int ok = 0;
    if (ConstValueMP(v, which) && (mpfr_set_str(parsed, digits, 10, MPFR_RNDN) == 0)) {
        mpfr_sub(diff, parsed, v, MPFR_RNDN);
        mpfr_abs(diff, diff, MPFR_RNDN);
        mpfr_set_ui(tol, 10, MPFR_RNDN);
        /* **必须是 10^(−dec)，不是 2^(−dec) 也不是 10^(+dec)**：容差的口径是
         * "第 D 位小数的 1 个末位单位"。rev5 自查抓到两处：① 原实现用
         * `mpfr_div_2ui` ⇒ 容差 = 2^(−dec)（dec=110 时 7.7e−34，比 10^(−110)
         * 宽 **24 个数量级**）⇒ 判据形同虚设；② 首版修正误写成 `mpfr_pow_ui`
         * ⇒ 容差 = 10^(+dec)（巨大）⇒ 同样恒绿。现取 `1 / 10^dec`。 */
        mpfr_pow_ui(tol, tol, static_cast<unsigned long>(dec), MPFR_RNDN);
        mpfr_ui_div(tol, 1, tol, MPFR_RNDN);
        *maxAbsDiff = ToD(diff);
        /* **严格小于**：截断到 D 位小数的误差恒 < 10^(−D)（尾数部分 < 1 个末位单位），
         * 四舍五入到 D 位的误差 ≤ 0.5·10^(−D) ⇒ 两者都满足 < ；而"末位错 1"的串
         * 其差 ≥ 10^(−D) ⇒ 必然越界 ⇒ 该判据仍能咬住末位错误。 */
        ok = (mpfr_cmp(diff, tol) < 0) ? 1 : 0;
    }
    mpfr_clears(v, parsed, diff, tol, nullptr);
    return ok;
}

/// 参照自身的可信度自检（全部项里的最大相对差）
double SelfCheckMaxRelDiff()
{
    xmrefadv::XmRefSelfCheckItem items[kSelfCheckItems];
    const int n = SelfCheck(items, kSelfCheckItems);
    double worst = 0.0;
    for (int i = 0; i < n; ++i) {
        worst = MaxNaNAware(worst, items[i].relDiff);
    }
    return worst;
}

/// 参照自身的可信度自检（**逐项**结果）
/// @param[out] out  逐项结果（容量 maxItems）
/// @param[in]  maxItems 容量
/// @return 实际项数
int SelfCheckItems(xmrefadv::XmRefSelfCheckItem* out, int maxItems)
{
    return SelfCheck(out, maxItems);
}

} /* namespace xmrefadv */
