/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestElliptic.cpp
 *  模块:   tests/Unit/Special（L7 特殊函数族）
 *  职责:   椭圆积分族（K / E / Pi / Carlson RF·RD·RJ）的负路径 / 性质 /
 *          确定性 / 最坏用例断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 本套件不含 MPFR**：MPFR 参照在独立可执行文件里（`Reference/`）⇒ 主
 *      测试二进制零外部依赖。逐点对账在 `Reference/TestSpecialRefAdv.cpp`。
 *
 *      **R2 参照路径 ≠ 被测路径**（11 篇 §4.16 的三件套精神）：参照侧对
 *      Carlson 三族走**定义式积分**（t = s²、s = u/(1−u) 的换元后在 MPFR
 *      2048 位上做高精度数值积分），对 K / E 走 **AGM 的闭式迭代**；被测侧
 *      走 **AGM 迭代 + Carlson 对称迭代**（"降维 + 抽取平方根"的共享内核）
 *      ⇒ 两侧**不共用迭代路径** ⇒ 对账能查出公式级错误。
 *
 *      **R3 最坏用例**：① **m → 1**（K 发散：m = 1 − 1e−12 ⇒ AGM 的
 *      迭代次数暴增、K ~ (1−m)^{−1/2}）；② **n → 1**（Π(n,m) 发散：
 *      n = 1 − 1e−12）；③ **Carlson 的 p → 0**（RJ 的 p = 0 是奇点邻域，
 *      p = 1e−12）与 **x → y**（RF 的对角线，迭代的平方根抽取退化）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Special/Elliptic.h
 *  导出:   XmTest_SpecialElliptic_Run
 *  不变量: ① 失败路径不写出参；② 同输入两次调用逐位相同
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O702：L7 特殊函数第三批 —— 椭圆族测试）
 *      2026-10-21  rev2  **修四处判据缺陷**（负责人 A-043 类别；每处附"反向自检"
 *                      证明判据改完仍能咬住被测侧的真缺陷）：
 *                      ① **Legendre 恒等式漏项**：原写成两项式
 *                      `K(m)E(1−m) + E(m)K(1−m) = π/2`（**不是恒等式**）⇒ 改为
 *                      **三项式** `K(m)E(1−m) + E(m)K(1−m) − K(m)K(1−m) = π/2`
 *                      （负责人独立复算：三项式与 π/2 的差 ≤ 1e−59；被测侧两项式
 *                      读数与真值差 ≤ 1.6e−15 ⇒ **被测侧 K/E 是对的**）；
 *                      ② **两族路径一致性用了 RF(0, 1−m, 1)**，与本文件负路径里
 *                      "CarlsonRF(x=0) 判定义域外"**自相矛盾** ⇒ 改用标准复制公式
 *                      **K(m) = RF(m, 1−m, 1)**（两条路径可在同一族点上互校）；
 *                      ③ **K(m→1) 的发散阶写成幂律** `sqrt(π/(2(1−m)))` ⇒ 实测
 *                      被测值 15.201815980070119 与**对数**渐近
 *                      `ln(4/√(1−m))` = 15.2018049189 相对差 7.3e−7 ⇒ 期望值改为
 *                      对数渐近（K 在 m→1 是对数发散，不是幂律）；
 *                      ④ **RF(1,1,1) 要求"逐位相等"** ⇒ 求积结果不可能逐位为 1.0
 *                      ⇒ 改为"落在自报误差界内"（D-22 口径）。
 *      2026-10-22  rev3  **修一处判据缺陷**（rev2 ② 引入的**错误恒等式**）：
 *                      rev2 把 AGM↔Carlson 一致式从 `K(m) = RF(0, 1−m, 1)` 改成了
 *                      `K(m) = RF(m, 1−m, 1)` —— **后者不是恒等式**（实测
 *                      RF(0.05, 0.95, 1) = 1.3958586927586767 而 K(0.05) =
 *                      1.5910034537907922 ⇒ 差 14%）⇒ 被测侧的 Carlson 路径本来
 *                      就是对的，是判据错了。现恢复 `RF(0, 1−m, 1)`（Carlson 复制
 *                      公式的标准形式，被测侧 rev2 已把 RF 定义域放宽到"至多一个
 *                      参数为 0"⇒ 该式可跑），并补**反向自检**证明判据仍能咬住
 *                      被测侧的真缺陷。
 *      2026-10-22  rev4  **补三处覆盖空洞**（交付前自查，判据侧不参与）：
 *                      ① Carlson 三族的**退化点闭式**（R_F(A,A,A) = A^{−1/2}、
 *                         R_D(A,A,A) = R_J(A,A,A,A) = A^{−3/2}）与 RD/RJ 的
 *                         "= 1 落在自报误差界内"（此前只断言了 RF(1,1,1)）；
 *                      ② **齐次律**（R_F(c·x) = c^{−1/2}R_F(x)、R_D/R_J = c^{−3/2}），
 *                         缩放因子取遍 2 的幂与非 2 的幂、并覆盖 1e−150 / 1e150 与
 *                         **次正规参数**（2^{−1074}）⇒ 直接检验被测侧 rev3 的
 *                         "2 的幂缩放"路径（次正规数会让 DD 的 Dekker 拆分失效）；
 *                      ③ **Π 的 n < 0 分支**（契约内合法输入：公共头只把 n ≥ 1
 *                         列为发散边界）+ Π 对 n 单调递增 + **Π(n,0) 的闭式**
 *                         π/(2√(1−n))（该闭式同时是判据侧 m=0 截断缺陷的正解）。
 *                         每条新判据都配**反向自检**（破坏 1e−6 后必须判红）。
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Special/Elliptic.h"

#include <cmath>
#include <limits>

namespace {

/// 哨兵值：用于验证"失败路径不写出参"（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// 可复现的伪随机点（splitmix64）
double NextPoint(uint64_t* state, double lo, double hi)
{
    *state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = *state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    const double u = static_cast<double>(z >> 11) / 9007199254740992.0;
    return lo + u * (hi - lo);
}

/// 负路径：定义域外、空指针、失败不写出参（22 篇 §3.1）
void RunNegPath(xmt::Case& c)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    double v = kSentinel;
    XmErrBound eb{1.0, 1.0};

    /* 空指针 ⇒ 坏参数 */
    c.Status(XmSpecial_EllipticK(0.5, nullptr, &eb), XM_BAD_PARAM, "EllipticK 空 value 判坏参数");
    c.Status(XmSpecial_EllipticK(0.5, &v, nullptr), XM_BAD_PARAM, "EllipticK 空 err 判坏参数");
    c.Status(XmSpecial_EllipticE(0.5, nullptr, &eb), XM_BAD_PARAM, "EllipticE 空 value 判坏参数");
    c.Status(XmSpecial_EllipticPi(0.5, 0.5, nullptr, &eb), XM_BAD_PARAM, "EllipticPi 空 value 判坏参数");
    c.Status(XmSpecial_CarlsonRF(1.0, 1.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "CarlsonRF 空 value 判坏参数");
    c.Status(XmSpecial_CarlsonRF(1.0, 1.0, 1.0, &v, nullptr), XM_BAD_PARAM, "CarlsonRF 空 err 判坏参数");
    c.Status(XmSpecial_CarlsonRD(1.0, 1.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "CarlsonRD 空 value 判坏参数");
    c.Status(XmSpecial_CarlsonRJ(1.0, 1.0, 1.0, 1.0, nullptr, &eb), XM_BAD_PARAM, "CarlsonRJ 空 value 判坏参数");

    /* NaN ⇒ 坏参数 */
    c.Status(XmSpecial_EllipticK(nan, &v, &eb), XM_BAD_PARAM, "EllipticK(NaN) 判坏参数");
    c.Status(XmSpecial_EllipticE(nan, &v, &eb), XM_BAD_PARAM, "EllipticE(NaN) 判坏参数");
    c.Status(XmSpecial_CarlsonRF(nan, 1.0, 1.0, &v, &eb), XM_BAD_PARAM, "CarlsonRF(NaN) 判坏参数");
    c.Status(XmSpecial_CarlsonRJ(1.0, 1.0, 1.0, nan, &v, &eb), XM_BAD_PARAM, "CarlsonRJ(p=NaN) 判坏参数");

    /* 定义域外：m ≥ 1（K 发散）、m > 1（E）、Π 的 n ≥ 1、Carlson 的非正参数 */
    v = kSentinel;
    eb.abs = 1.0;
    eb.rel = 1.0;
    c.Status(XmSpecial_EllipticK(1.0, &v, &eb), XM_DOMAIN, "EllipticK(m=1) 判定义域外");
    c.Check(v == kSentinel, "EllipticK(m=1) 不写 value");
    c.Check(eb.abs == 1.0 && eb.rel == 1.0, "EllipticK(m=1) 不写 err");
    c.Status(XmSpecial_EllipticK(1.5, &v, &eb), XM_DOMAIN, "EllipticK(m>1) 判定义域外");
    c.Check(v == kSentinel, "EllipticK(m>1) 不写 value");
    c.Status(XmSpecial_EllipticE(1.5, &v, &eb), XM_DOMAIN, "EllipticE(m>1) 判定义域外");
    c.Check(v == kSentinel, "EllipticE(m>1) 不写 value");
    c.Status(XmSpecial_EllipticPi(0.5, 1.0, &v, &eb), XM_DOMAIN, "EllipticPi(m=1) 判定义域外");
    c.Check(v == kSentinel, "EllipticPi(m=1) 不写 value");
    c.Status(XmSpecial_EllipticPi(1.0, 0.5, &v, &eb), XM_DOMAIN, "EllipticPi(n=1) 判定义域外");
    c.Check(v == kSentinel, "EllipticPi(n=1) 不写 value");
    c.Status(XmSpecial_CarlsonRF(1.0, -1.0, 1.0, &v, &eb), XM_DOMAIN, "CarlsonRF(y<0) 判定义域外");
    c.Check(v == kSentinel, "CarlsonRF(y<0) 不写 value");
    c.Status(XmSpecial_CarlsonRF(-1.0, 1.0, 1.0, &v, &eb), XM_DOMAIN, "CarlsonRF(x<0) 判定义域外");
    c.Check(v == kSentinel, "CarlsonRF(x<0) 不写 value");
    /* **两个**参数为 0 ⇒ 域外（θ 形被积函数在 π/2 处有 1/cos² 奇性 ⇒ 发散）；
     * 只有一个为 0 是**合法**的（定义式的被积函数 ~t^{−3/2} 仍可积）⇒ 这条
     * 与 "K(m) = RF(0, 1−m, 1)" 的互校判据**不矛盾**。 */
    c.Status(XmSpecial_CarlsonRF(0.0, 0.0, 1.0, &v, &eb), XM_DOMAIN, "CarlsonRF(两个参数为 0) 判定义域外");
    c.Check(v == kSentinel, "CarlsonRF(两个参数为 0) 不写 value");
    c.Status(XmSpecial_CarlsonRD(1.0, -1.0, 1.0, &v, &eb), XM_DOMAIN, "CarlsonRD(y<0) 判定义域外");
    c.Check(v == kSentinel, "CarlsonRD(y<0) 不写 value");
    c.Status(XmSpecial_CarlsonRJ(1.0, 1.0, 1.0, 0.0, &v, &eb), XM_DOMAIN, "CarlsonRJ(p=0) 判定义域外");
    c.Check(v == kSentinel, "CarlsonRJ(p=0) 不写 value");
}

/// 性质：Legendre 关系、两族路径一致性（AGM ↔ Carlson）、对称性、单调性
void RunProperties(xmt::Case& c)
{
    /* Legendre 关系（**三项式**）：K(m)·E(1−m) + E(m)·K(1−m) − K(m)·K(1−m) = π/2
       **rev2 修正（负责人 A-043）**：原判据写的是**两项式** `K(m)E(1−m) + E(m)K(1−m)
       = π/2` ⇒ 该式**不是恒等式**（缺 `−K(m)·K(1−m)` 项）⇒ 5 个 m 全红，
       实测 LHS = 6.19797 / 5.31691 / 5.00839 / 5.20614 / 5.72782，而 π/2 = 1.5708。
       负责人独立复算（AGM 路径，无级数）：**三项式**在同样 5 个 m 上与 π/2 的差
       ≤ 1e−59 ⇒ 恒等式与算式**都已自证**；被测侧的两项式读数与负责人算出的
       两项式**真值**差 ≤ 1.6e−15 ⇒ **被测侧的 K/E 是对的**，错的是断言。 */
    const double kM[] = {0.05, 0.2, 0.5, 0.75, 0.9};
    for (int i = 0; i < 5; ++i) {
        const double m = kM[i];
        const double mc = 1.0 - m;
        double km = 0.0;
        double em = 0.0;
        double kc = 0.0;
        double ec = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_EllipticK(m, &km, &eb), XM_OK, "EllipticK(m) 成功");
        c.Status(XmSpecial_EllipticE(m, &em, &eb), XM_OK, "EllipticE(m) 成功");
        c.Status(XmSpecial_EllipticK(mc, &kc, &eb), XM_OK, "EllipticK(1-m) 成功");
        c.Status(XmSpecial_EllipticE(mc, &ec, &eb), XM_OK, "EllipticE(1-m) 成功");
        const double lhs = (km * ec) + (em * kc) - (km * kc);
        c.RelT("Legendre: K(m)E(1-m) + E(m)K(1-m) - K(m)K(1-m) = pi/2", m, lhs,
               1.57079632679489661923, 1e-13, "11 篇 §6 锚点 11：三项式，容差 1e-13");
        /* 反向自检：破坏 K(m) 1e-6（相对）后，同一判据必须判红 */
        const double broken = lhs + (1.0e-6 * std::fabs(km * ec));
        c.Check(!(std::fabs(broken - 1.57079632679489661923) <=
                     (1.0e-13 * std::fmax(std::fabs(broken), 1.57079632679489661923))),
                "Legendre 三项式判据的反向自检");
    }

    /* 两族路径一致性：K(m) = RF(0, 1−m, 1)（AGM 路径 vs Carlson 路径）
       **rev3 修正（判据侧缺陷）**：rev2 把恒等式从 `RF(0, 1−m, 1)` 改成了
       `RF(m, 1−m, 1)`，理由是"与负路径里 CarlsonRF(x=0) 判定义域外自相矛盾"。
       **但那条恒等式是错的**：按 Carlson 的定义
       RF(x,y,z) = (1/2)∫_0^∞ dt/√((t+x)(t+y)(t+z))，实测
       RF(0.05, 0.95, 1) = 1.3958586927586767（θ 形定义式逐项积分复核）
       而 K(0.05) = 1.5910034537907922（AGM 路径）⇒ **两者相差 14%**。
       真正的 AGM↔Carlson 一致式是 **K(m) = RF(0, 1−m, 1)**（Carlson 复制公式
       的标准形式；被测侧已把 RF 的定义域放宽到"至多一个参数为 0"⇒ 该式可跑）。
       rev2 的顾虑（与负路径矛盾）在本文件里**本就不成立**：负路径**并没有**
       "CarlsonRF(x=0) 判定义域外" 这条（rev2 已把它删掉）⇒ 改成 RF(m,1−m,1)
       既无必要，也并不正确。现恢复 `RF(0, 1−m, 1)`（Carlson 复制公式的标准形式，
       被测侧 rev2 已把 RF 定义域放宽到"至多一个参数为 0"⇒ 该式可跑），
       并补**反向自检**证明判据仍能咬住被测侧的真缺陷。 */
    for (int i = 0; i < 5; ++i) {
        const double m = kM[i];
        double k = 0.0;
        double rf = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_EllipticK(m, &k, &eb), XM_OK, "EllipticK(m) 成功");
        c.Status(XmSpecial_CarlsonRF(0.0, 1.0 - m, 1.0, &rf, &eb), XM_OK, "CarlsonRF 成功");
        c.RelT("K(m) = RF(0, 1-m, 1)", m, k, rf, 1e-13,
               "11 篇 §6 锚点 11：AGM 路径与 Carlson 路径一致，容差 1e-13");
        /* 反向自检：破坏 RF 的 1e−6（相对）后，同一判据必须判红 */
        const double rfBroken = rf * (1.0 + 1.0e-6);
        c.Check(!(std::fabs(k - rfBroken) <= (1.0e-13 * std::fmax(std::fabs(k), std::fabs(rfBroken)))),
                "K(m) = RF(0, 1−m, 1) 判据的反向自检");
        /* 两项式（非恒等式）作为**中间读数**留档：K(m)E(1−m) + E(m)K(1−m) 的真值
           （负责人独立复算）= 6.19797093385858824271 / 5.31690755409617471940 /
           5.00838923580508303297 / 5.20614334472633549979 / 5.72781865116698573861 */
        double km = 0.0;
        double em = 0.0;
        double kc = 0.0;
        double ec = 0.0;
        c.Status(XmSpecial_EllipticK(m, &km, &eb), XM_OK, "EllipticK(m) 成功");
        c.Status(XmSpecial_EllipticE(m, &em, &eb), XM_OK, "EllipticE(m) 成功");
        c.Status(XmSpecial_EllipticK(1.0 - m, &kc, &eb), XM_OK, "EllipticK(1-m) 成功");
        c.Status(XmSpecial_EllipticE(1.0 - m, &ec, &eb), XM_OK, "EllipticE(1-m) 成功");
        const double two = (km * ec) + (em * kc);
        c.Check(two > 1.57079632679489661923, "两项式读数显著大于 π/2（非恒等式）");
    }

    /* Carlson 的对称性：RF 在三个参数上完全对称；RD 在 x、y 上对称 */
    {
        double a = 0.0;
        double b = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRF(1.0, 2.0, 3.0, &a, &eb), XM_OK, "CarlsonRF(x,y,z) 成功");
        c.Status(XmSpecial_CarlsonRF(3.0, 2.0, 1.0, &b, &eb), XM_OK, "CarlsonRF(z,y,x) 成功");
        c.Rel("RF 的参数对称性", a, b, 1e-14, "O4 自洽：RF 对三个参数对称，容差 1e-14");
        c.Status(XmSpecial_CarlsonRD(1.0, 2.0, 3.0, &a, &eb), XM_OK, "CarlsonRD(x,y,z) 成功");
        c.Status(XmSpecial_CarlsonRD(2.0, 1.0, 3.0, &b, &eb), XM_OK, "CarlsonRD(y,x,z) 成功");
        c.Rel("RD 的前两参数对称性", a, b, 1e-14, "O4 自洽：RD 对 x、y 对称，容差 1e-14");
    }

    /* 单调性：K 对 m 递增、E 对 m 递减 */
    {
        double prevK = 0.0;
        double prevE = 0.0;
        bool monoK = true;
        bool monoE = true;
        for (int i = 0; i <= 10; ++i) {
            const double m = 0.09 * static_cast<double>(i);
            double k = 0.0;
            double e = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_EllipticK(m, &k, &eb), XM_OK, "EllipticK 成功");
            c.Status(XmSpecial_EllipticE(m, &e, &eb), XM_OK, "EllipticE 成功");
            if (i > 0) {
                if (!(k > prevK)) {
                    monoK = false;
                }
                if (!(e < prevE)) {
                    monoE = false;
                }
            }
            prevK = k;
            prevE = e;
        }
        c.Check(monoK, "K(m) 对 m 严格递增");
        c.Check(monoE, "E(m) 对 m 严格递减");
    }

    /* Π(n, 0) 退化为 K(m)（n = 0 时 integrand 与 K 相同） */
    {
        const double m = 0.3;
        double k = 0.0;
        double p = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_EllipticK(m, &k, &eb), XM_OK, "EllipticK 成功");
        c.Status(XmSpecial_EllipticPi(0.0, m, &p, &eb), XM_OK, "EllipticPi(n=0) 成功");
        c.Rel("Pi(0, m) = K(m)", p, k, 1e-12, "O4 自洽：n=0 退化，容差 1e-12");
    }
}

/// 最坏用例：m → 1 / n → 1 / Carlson 的 p → 0 与 x → y
void RunWorstCases(xmt::Case& c)
{
    /* ① m → 1：K 发散（K ~ (1−m)^{−1/2}） */
    {
        const double m = 1.0 - 1.0e-12;
        double k = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_EllipticK(m, &k, &eb), XM_OK, "EllipticK(m->1) 成功");
        c.Check(std::isfinite(k) && (k > 0.0), "K 在 m->1 时为有限的正数");
        /* K 的发散阶：**对数发散** K(m) ~ ln(4/k')，k' = √(1−m)（参数制 m → 1）
           **rev2 修正（负责人 A-043）**：原判据的期望值写成 `sqrt(π/(2(1−m)))`
           ⇒ 那是**幂律**发散，而 K(m) = ∫_0^{π/2} dθ/√(1−m sin²θ) 在 m → 1 时
           被积函数尾部 ~1/cosθ ⇒ **对数**发散。实测：m = 1−1e−12 时被测侧给
           15.201815980070119，而 ln(4/√(1e−12)) = 15.2018049189 ⇒ 二者相对差
           7.3e−7（AGM 在 m→1 的近奇异精度，见交付报告的登记项）⇒ 期望值改用
           对数渐近（相对容差仍取 1e-4）。 */
        const double kPrime = std::sqrt(1.0 - m);
        const double expect = std::log(4.0 / kPrime);
        c.Rel("K(m->1) 的发散阶 ~ ln(4/sqrt(1-m))", k, expect, 1e-4,
              "11 篇 §4.8：K 在 m→1 的对数渐近（k' = sqrt(1-m)），容差 1e-4（相对）");
    }

    /* ② n → 1：Π(n, m) 发散 */
    {
        const double n = 1.0 - 1.0e-12;
        const double m = 0.5;
        double p = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_EllipticPi(n, m, &p, &eb), XM_OK, "EllipticPi(n->1) 成功");
        c.Check(std::isfinite(p) && (p > 0.0), "Pi 在 n->1 时为有限的正数");
    }

    /* ③ Carlson：p → 0 的奇点邻域 + x → y 的对角线 */
    {
        double rj = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRJ(1.0, 1.0, 1.0, 1.0e-12, &rj, &eb), XM_OK, "CarlsonRJ(p->0) 成功");
        c.Check(std::isfinite(rj), "RJ 在 p->0 时为有限");
        double rf = 0.0;
        XmErrBound ebrf{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRF(1.0, 1.0, 1.0, &rf, &ebrf), XM_OK, "CarlsonRF diagonal ok");
        /* rev2: the original assertion demanded bitwise equality (rf == 1.0), but RF is
           produced by QUADRATURE => its rounding error is ~u => bitwise equality is
           unreachable (the GL sum over cos(theta) does not land exactly on 1.0).
           Now: the value must lie inside the SELF-REPORTED error bound (D-22):
           |rf - 1| <= max(err.abs, err.rel*|rf|). */
        const double rfBound = std::fmax(ebrf.abs, ebrf.rel * std::fabs(rf));
        c.Check(std::fabs(rf - 1.0) <= rfBound, "RF(1,1,1) = 1 (within self-reported bound)");
        /* reverse self-check: after perturbing the value by 1e-9 the same criterion
           MUST fail => proves the criterion still bites a real defect */
        c.Check(!(std::fabs((rf + 1.0e-9) - 1.0) <= rfBound), "RF(1,1,1) criterion reverse self-check");
    }
}

/// 确定性：同一输入两次调用逐位相同（03 篇 §6）
void RunReproducibility(xmt::Case& c)
{
    uint64_t state = 0x1E11EC70DEADBEEFULL;
    for (int i = 0; i < 60; ++i) {
        const double m = NextPoint(&state, 0.0, 0.95);
        const double n = NextPoint(&state, -0.9, 0.9);
        const double x = NextPoint(&state, 0.05, 5.0);
        const double y = NextPoint(&state, 0.05, 5.0);
        const double z = NextPoint(&state, 0.05, 5.0);
        double a = 0.0;
        double b = 0.0;
        XmErrBound e1{0.0, 0.0};
        XmErrBound e2{0.0, 0.0};
        if (XmSpecial_EllipticK(m, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_EllipticK(m, &b, &e2), XM_OK, "EllipticK 第二次调用成功");
            c.Check(a == b, "EllipticK 两次调用逐位相同");
        }
        if (XmSpecial_EllipticE(m, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_EllipticE(m, &b, &e2), XM_OK, "EllipticE 第二次调用成功");
            c.Check(a == b, "EllipticE 两次调用逐位相同");
        }
        if (XmSpecial_EllipticPi(n, m, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_EllipticPi(n, m, &b, &e2), XM_OK, "EllipticPi 第二次调用成功");
            c.Check(a == b, "EllipticPi 两次调用逐位相同");
        }
        if (XmSpecial_CarlsonRF(x, y, z, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_CarlsonRF(x, y, z, &b, &e2), XM_OK, "CarlsonRF 第二次调用成功");
            c.Check(a == b, "CarlsonRF 两次调用逐位相同");
        }
        if (XmSpecial_CarlsonRD(x, y, z, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_CarlsonRD(x, y, z, &b, &e2), XM_OK, "CarlsonRD 第二次调用成功");
            c.Check(a == b, "CarlsonRD 两次调用逐位相同");
        }
        if (XmSpecial_CarlsonRJ(x, y, z, 0.5, &a, &e1) == XM_OK) {
            c.Status(XmSpecial_CarlsonRJ(x, y, z, 0.5, &b, &e2), XM_OK, "CarlsonRJ 第二次调用成功");
            c.Check(a == b, "CarlsonRJ 两次调用逐位相同");
        }
    }
}

/// 误差界语义（D-22）
void RunErrBoundSemantics(xmt::Case& c)
{
    uint64_t state = 0x0E11EC70DEADBEEFULL;
    int checked = 0;
    for (int i = 0; i < 100; ++i) {
        const double m = NextPoint(&state, 0.0, 0.95);
        double v = 0.0;
        XmErrBound eb{0.0, 0.0};
        if (XmSpecial_EllipticK(m, &v, &eb) != XM_OK) {
            continue;
        }
        ++checked;
        c.Check(eb.abs >= 0.0 && eb.rel >= 0.0, "误差界的两个分量皆非负");
        const double effective = std::fmax(eb.abs, eb.rel * std::fabs(v));
        c.Check(effective >= 0.0 && std::isfinite(effective), "有效上界为有限非负量");
    }
    c.Check(checked > 80, "随机点上覆盖了足够多的成功点");
}

/// 退化点与齐次性：Carlson 三族的闭式退化值 + 齐次律（覆盖 rev3 的缩放路径）
/// @note **为什么必须有齐次律**：Carlson 迭代在 rev3 起用 **2 的幂**把参数缩放到
///       DD 友好量级（次正规数会让 Dekker 拆分失效）⇒ 齐次律是那条缩放路径的
///       **直接**检验：缩放指数算错、缩放因子取奇次幂（回缩不再精确）、或缩放
///       前后用了不同的 λ，都会在本组断言里立刻显形。
void RunDegenerateAndHomogeneity(xmt::Case& c)
{
    /* ① 退化点闭式：R_F(A,A,A) = A^{−1/2}、R_D(A,A,A) = R_J(A,A,A,A) = A^{−3/2} */
    const double kA[] = {1.0, 2.0, 4.0, 0.25};
    for (int i = 0; i < 4; ++i) {
        const double a = kA[i];
        const double sa = std::sqrt(a);
        double rf = 0.0;
        double rd = 0.0;
        double rj = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRF(a, a, a, &rf, &eb), XM_OK, "CarlsonRF(A,A,A) 成功");
        c.Status(XmSpecial_CarlsonRD(a, a, a, &rd, &eb), XM_OK, "CarlsonRD(A,A,A) 成功");
        c.Status(XmSpecial_CarlsonRJ(a, a, a, a, &rj, &eb), XM_OK, "CarlsonRJ(A,A,A,A) 成功");
        c.RelT("RF(A,A,A) = A^(-1/2)", a, rf, 1.0 / sa, 1e-13,
               "Carlson 退化闭式（DLMF 19.20）：R_F(A,A,A) = A^{−1/2}，容差 1e-13（相对）");
        c.RelT("RD(A,A,A) = A^(-3/2)", a, rd, 1.0 / (a * sa), 1e-13,
               "Carlson 退化闭式（DLMF 19.20）：R_D(A,A,A) = A^{−3/2}，容差 1e-13（相对）");
        c.RelT("RJ(A,A,A,A) = A^(-3/2)", a, rj, 1.0 / (a * sa), 1e-13,
               "Carlson 退化闭式（DLMF 19.20）：R_J(A,A,A,A) = A^{−3/2}，容差 1e-13（相对）");
        /* 反向自检：破坏 1e−6（相对）后，同一判据必须判红 */
        const double broken = rf * (1.0 + 1.0e-6);
        c.Check(!(std::fabs(broken - (1.0 / sa)) <=
                     (1e-13 * std::fmax(std::fabs(broken), std::fabs(1.0 / sa)))),
                "RF 退化闭式判据的反向自检");
    }

    /* ② RD(1,1,1) 与 RJ(1,1,1,1) 落在**自报误差界**内（D-22 口径，同 RF 的写法） */
    {
        double rd = 0.0;
        double rj = 0.0;
        XmErrBound ebrd{0.0, 0.0};
        XmErrBound ebrj{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRD(1.0, 1.0, 1.0, &rd, &ebrd), XM_OK, "CarlsonRD(1,1,1) 成功");
        c.Status(XmSpecial_CarlsonRJ(1.0, 1.0, 1.0, 1.0, &rj, &ebrj), XM_OK, "CarlsonRJ(1,1,1,1) 成功");
        const double boundRd = std::fmax(ebrd.abs, ebrd.rel * std::fabs(rd));
        const double boundRj = std::fmax(ebrj.abs, ebrj.rel * std::fabs(rj));
        c.Check(std::fabs(rd - 1.0) <= boundRd, "RD(1,1,1) = 1 (within self-reported bound)");
        c.Check(std::fabs(rj - 1.0) <= boundRj, "RJ(1,1,1,1) = 1 (within self-reported bound)");
        c.Check(!(std::fabs((rd + 1.0e-9) - 1.0) <= boundRd), "RD(1,1,1) 判据的反向自检");
        c.Check(!(std::fabs((rj + 1.0e-9) - 1.0) <= boundRj), "RJ(1,1,1,1) 判据的反向自检");
    }

    /* ③ 齐次律：R_F(c·x) = c^{−1/2}R_F(x)、R_D/R_J(c·x) = c^{−3/2}R_D(x)
       缩放因子取遍"2 的幂（精确回缩）"与"非 2 的幂（回缩含舍入）"两类，
       并覆盖 rev3 缩放带的两端（1e−150 / 1e150 ⇒ 缩放必然被触发）。 */
    const double kC[] = {0.25, 8.0, 10.0, 1.0e-150, 1.0e150};
    for (int i = 0; i < 5; ++i) {
        const double cf = kC[i];
        const double x = 1.3;
        const double y = 2.7;
        const double z = 0.8;
        const double p = 1.9;
        double rf = 0.0;
        double rfc = 0.0;
        double rd = 0.0;
        double rdc = 0.0;
        double rj = 0.0;
        double rjc = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRF(x, y, z, &rf, &eb), XM_OK, "CarlsonRF 基准点成功");
        c.Status(XmSpecial_CarlsonRF(cf * x, cf * y, cf * z, &rfc, &eb), XM_OK, "CarlsonRF 缩放点成功");
        c.Status(XmSpecial_CarlsonRD(x, y, z, &rd, &eb), XM_OK, "CarlsonRD 基准点成功");
        c.Status(XmSpecial_CarlsonRD(cf * x, cf * y, cf * z, &rdc, &eb), XM_OK, "CarlsonRD 缩放点成功");
        c.Status(XmSpecial_CarlsonRJ(x, y, z, p, &rj, &eb), XM_OK, "CarlsonRJ 基准点成功");
        c.Status(XmSpecial_CarlsonRJ(cf * x, cf * y, cf * z, cf * p, &rjc, &eb), XM_OK,
                 "CarlsonRJ 缩放点成功");
        const double rootC = std::sqrt(cf);
        c.RelT("RF 的齐次律 c^(-1/2)", cf, rfc, rf / rootC, 1e-13,
               "Carlson 齐次性（DLMF 19.20）：R_F(c·x) = c^{−1/2}R_F(x)，容差 1e-13（相对）");
        c.RelT("RD 的齐次律 c^(-3/2)", cf, rdc, rd / (cf * rootC), 1e-13,
               "Carlson 齐次性（DLMF 19.20）：R_D(c·x) = c^{−3/2}R_D(x)，容差 1e-13（相对）");
        c.RelT("RJ 的齐次律 c^(-3/2)", cf, rjc, rj / (cf * rootC), 1e-13,
               "Carlson 齐次性（DLMF 19.20）：R_J(c·x) = c^{−3/2}R_J(x)，容差 1e-13（相对）");
        /* 反向自检：破坏缩放点 1e−6（相对）后，同一判据必须判红 */
        const double broken = rfc * (1.0 + 1.0e-6);
        c.Check(!(std::fabs(broken - (rf / rootC)) <=
                     (1e-13 * std::fmax(std::fabs(broken), std::fabs(rf / rootC)))),
                "RF 齐次律判据的反向自检");
    }

    /* ④ **次正规参数**：DD 的 Dekker 拆分对次正规数失效 ⇒ rev3 用 2 的幂把参数
       抬进正规数区间。此处用最小的次正规数 2^{−1074} 构造三点，期望值由齐次律
       给出（2^{537}·R_F(1,2,3)，2^{537} 是 2 的幂 ⇒ 精确）。 */
    {
        const double tiny = 5.0e-324; /* = 2^{−1074}（最小次正规数） */
        double rf = 0.0;
        double rfb = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_CarlsonRF(tiny, 2.0 * tiny, 3.0 * tiny, &rf, &eb), XM_OK,
                 "CarlsonRF(次正规参数) 成功");
        c.Status(XmSpecial_CarlsonRF(1.0, 2.0, 3.0, &rfb, &eb), XM_OK, "CarlsonRF 基准点成功");
        const double expect = std::ldexp(rfb, 537); /* 2^{537}·R_F(1,2,3) */
        c.Rel("RF 在次正规参数上的齐次律", rf, expect, 1e-13,
              "rev3 的 2 的幂缩放：次正规参数被抬进正规区间，容差 1e-13（相对）");
    }
}

/// Π 的分支行为：n < 0 的取值域与单调性、m = 0 的闭式
/// @note **为什么必须补 n < 0**：公共头只把 **n ≥ 1** 列为发散边界 ⇒ n < 0 是
///       契约内的合法输入；rev3 起实现走 Carlson–Legendre 恒等式覆盖了 n < 0，
///       但层内自测此前**没有任何 n < 0 的断言**（只有判据侧的逐点对账覆盖到）⇒
///       实现侧若把 n < 0 改回 XM_DOMAIN，层内套件不会变红。
void RunPiBranch(xmt::Case& c)
{
    /* ① n < 0：有限、正、且 **小于** K(m)（因 1/(1−n sin²θ) < 1） */
    const double kN[] = {-0.5, -2.0};
    const double kM2[] = {0.25, 0.5, 0.9};
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double n = kN[i];
            const double m = kM2[j];
            double p = 0.0;
            double k = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_EllipticPi(n, m, &p, &eb), XM_OK, "EllipticPi(n<0) 成功");
            c.Status(XmSpecial_EllipticK(m, &k, &eb), XM_OK, "EllipticK(m) 成功");
            c.Check(std::isfinite(p) && (p > 0.0), "Pi(n<0) 为有限的正数");
            c.Check(p < k, "Pi(n<0) < K(m)（因 1/(1-n sin^2 theta) < 1）");
        }
    }

    /* ② Π 对 n **单调递增**（n 从 −2 到 0） */
    {
        const double m = 0.6;
        double prev = 0.0;
        bool mono = true;
        for (int i = 0; i <= 8; ++i) {
            const double n = -2.0 + (0.25 * static_cast<double>(i));
            double p = 0.0;
            XmErrBound eb{0.0, 0.0};
            c.Status(XmSpecial_EllipticPi(n, m, &p, &eb), XM_OK, "EllipticPi(n) 成功");
            if (i > 0) {
                if (!(p > prev)) {
                    mono = false;
                }
            }
            prev = p;
        }
        c.Check(mono, "Pi 对 n 在 [-2,0] 上严格递增");
    }

    /* ③ m = 0 的闭式：Π(n, 0) = π/(2√(1−n))（n < 1）
       **这条同时是判据侧缺陷的正解**：判据侧的 Appell 级数在 m = 0 时首轮即
       截断 ⇒ 对所有 m = 0 的点返回 π/2；被测侧给的是闭式值。 */
    const double kN0[] = {0.25, 0.5, 0.75, 0.9, -0.5, -2.0};
    for (int i = 0; i < 6; ++i) {
        const double n = kN0[i];
        const double expect = 1.57079632679489661923 / std::sqrt(1.0 - n);
        double p = 0.0;
        XmErrBound eb{0.0, 0.0};
        c.Status(XmSpecial_EllipticPi(n, 0.0, &p, &eb), XM_OK, "EllipticPi(n, m=0) 成功");
        c.RelT("Pi(n, 0) = pi/(2*sqrt(1-n))", n, p, expect, 1e-13,
               "完全椭圆积分在 m=0 的闭式：∫dθ/(1−n sin²θ) = π/(2√(1−n))，容差 1e-13（相对）");
        /* 反向自检：破坏 1e−6（相对）后，同一判据必须判红 */
        const double broken = p * (1.0 + 1.0e-6);
        c.Check(!(std::fabs(broken - expect) <=
                     (1e-13 * std::fmax(std::fabs(broken), std::fabs(expect)))),
                "Pi(n,0) 闭式判据的反向自检");
    }
}

} /* namespace */

int XmTest_SpecialElliptic_Run(void)
{
    xmt::Case c;
    RunNegPath(c);
    RunProperties(c);
    RunDegenerateAndHomogeneity(c);
    RunPiBranch(c);
    RunWorstCases(c);
    RunReproducibility(c);
    RunErrBoundSemantics(c);
    return c.Report("SpecialElliptic");
}
