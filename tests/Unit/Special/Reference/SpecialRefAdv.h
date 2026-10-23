/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   SpecialRefAdv.h
 *  模块:   tests/Unit/Special/Reference（O1 强 oracle：MPFR 参照实现）
 *  职责:   L7 **第二批**七族（Bessel / Hypergeometric / Elliptic /
 *          ExponentialIntegral / Zeta / LambertW / Constants）的**独立**高精度参照
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **为什么参照侧要自己写（而不是调 MPFR 的同名函数）**：MPFR 4.2.2 **没有**
 *      一般阶 Bessel、超几何、椭圆/Carlson、Lambert W、Si/Ci/Fresnel 的内建
 *      （实测 `/usr/include/mpfr.h` 内无这些符号）；只有 `mpfr_zeta` / `mpfr_eint`
 *      / `mpfr_jn` / `mpfr_yn` / `mpfr_gamma_inc` / `mpfr_const_*` 可用。
 *      ⇒ 本文件对**每一族**都用 MPFR 的**算术基元**（+−×÷、exp/log/sin/cos/gamma）
 *      现场算出参照值。
 *
 *      **关键纪律：参照必须与被测走不同的算法路径**（核心组在正交多项式上已走通
 *      同一思路：参照 = 前向递推，被测 = Clenshaw 后向递推）。若两边用同一条
 *      公式，则只能查出常数与舍入错，查不出公式本身的错 ⇒ 不构成对账。
 *      逐族的"参照路径 / 被测路径 / 为什么不同"写在交付报告与 SpecialRefAdv.cpp
 *      的各族注释里。
 *
 *      **精度**：标称 **256 位**（≥200 位，21 篇 §4.1 的 O1 强 oracle 口径）；
 *      凡路径存在**相消**（一般阶 Bessel、超几何在 |x|→1、超几何级数的大项峰值）
 *      ⇒ 工作精度提到 **1024 位或按 x 提升**（见各族函数注释）⇒ 参照自身的噪声
 *      远低于任何被测误差 ⇒ 对账不被"参照噪声"淹没。
 *
 *      **零循环依赖**：参照侧**不引用** XMath 的任何实现（只引用公共头的枚举/类型）。
 *
 *      **R-BesselY-分派（rev10）**：Bessel Y 的参照**按区域**在三条**公式互异**的
 *      路径间分派（`mpfr_yn` / Schläfli 积分 / 反射式 / Hankel 渐近）⇒ **每个对账
 *      点上参照与被测的公式都不同源**。**为什么必须这样**：11 篇 §4.5 的红线要求
 *      "逐点对 MPFR 比对"，而 21 篇 §4.1 规定 **O1 参照不得与被测同源**——若参照
 *      与被测共用同一条恒等式（反射式），两边共享的公式错误会**互相抵消** ⇒ 判据
 *      永远绿 ⇒ 假绿（研究陷阱① 的要害）。
 *
 *      **奇异守卫（rev12）**：公共头的 `@retval XM_DOMAIN` 是**唯一权威**——被测侧
 *      在该点报 XM_DOMAIN，参照侧在该点必须报**非有限**（否则参照在奇异点上
 *      **静默给错值** ⇒ 判据链把它当真值去比 ⇒ 假绿）。本文件的导出层据此加了
 *      **奇异守卫**，逐条的**依据**抄自对应公共头（不另立标准）：
 *      | 参照                  | 守卫条件（公共头 `@retval XM_DOMAIN`） | 参照返回值 |
 *      |-----------------------|--------------------------------------|-----------|
 *      | `BesselJRef`          | x < 0 且 ν 非整数                     | NaN |
 *      | `BesselIRef`          | x < 0 且 ν 非整数                     | NaN |
 *      | `BesselKRef`          | x ≤ 0                                 | x=0 ⇒ +∞；x<0 ⇒ NaN |
 *      | `BesselYRef`          | x ≤ 0                                 | x=0 ⇒ −∞；x<0 ⇒ NaN |
 *      | `EllipticKRef`        | m ≥ 1                                 | m=1 ⇒ +∞；m>1 ⇒ NaN |
 *      | `EllipticERef`        | m > 1（**m = 1 在定义域内**）          | m=1 ⇒ **1**（精确）；m>1 ⇒ NaN |
 *      | `EllipticPiRef`       | m ≥ 1 或 n ≥ 1                        | n=1 ⇒ +∞；n>1 ⇒ NaN；m=1 ⇒ +∞ |
 *      | `CarlsonRJRef`        | p ≤ 0                                 | p=0 ⇒ +∞；p<0 ⇒ NaN |
 *      | `Hyp1F1Ref`           | b 为 0 或负整数                       | NaN |
 *      | `Hyp2F1Ref`           | c 为 0 或负整数；或 x=1 且 c−a−b ≤ 0   | NaN；+∞ |
 *      | `Hyp2F2Ref`           | c 或 d 为 0 或负整数                   | NaN |
 *      | `EiRef` / `E1Ref` / `CiRef` | x = 0（Ei）/ x ≤ 0（E1、Ci）      | −∞ / +∞ / −∞ |
 *      | `ZetaRef`             | s = 1                                 | +∞ |
 *      | `LambertWRef`         | x < −1/e；或 W₋₁ 且 x ≥ 0              | NaN（"无实值"≠"发散"） |
 *------------------------------------------------------------------------------
 *  依赖:   <mpfr.h>、<stdint.h>
 *  导出:   xmrefadv::*（见下）
 *  不变量: ① 全部参照值都是"正确舍入到 double"的值（MPFR_RNDN）；
 *          ② 参照侧零 XMath 实现依赖；
 *          ③ **数学上奇异或实域外的点 ⇒ 参照必须返回非有限**（rev12 奇异守卫）
 *  线程:   每次调用独立取用的 MPFR 变量（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：MPFR 参照）
 *      2026-10-21  rev2  补 `XmRefConst` 与 `ConstDigits`（常量十进制真值串的
 *                         MPFR 现算路径 ⇒ 驱动可逐字符核对被测侧的静态串）
 *      2026-10-22  rev3  补 `ConstDigitsCheck` 声明（常量十进制串的**数值**口径
 *                         核对 ⇒ 替换不可满足的"逐字符一致"判据；理由见实现处）
 *      2026-10-23  rev10 **Bessel Y 的参照改为"按区域分派的三条公式互异路径"**
 *                         （整数阶 `mpfr_yn` / 小 x Schläfli 积分 / 中 x 反射式 /
 *                         大 x Hankel 渐近）⇒ 与被测实现的公式在**每个对账点**上
 *                         都不同源（21 篇 §4.1）；新增 `BesselYCondFactor`
 *                         （参照侧独立算的相消放大因子 κ，供 ILLCOND 判据当基线）
 *      2026-10-23  rev12 **奇异守卫**：导出层按公共头的 `@retval XM_DOMAIN` 加
 *                         守卫（数学上奇异 / 实域外的点 ⇒ 参照必须返回**非有限**），
 *                         逐条依据见上方表格；原先那些点上参照给的是**有限错值**
 *                         （K(1)=8.1245…、E(1)=1.000000625…、Π(1,1)=2.16e7… 等）
 *                         ⇒ 属"静默给错值"形态 ⇒ 判据链会把它当真值去比。
 *                         **覆盖全部八族**（Bessel / 椭圆 / Carlson / 超几何 /
 *                         指数积分 / ζ / Lambert W / 常量）⇒ 因为
 *                         `CheckTrueBound` 是**八族共用**的，合法非有限必须
 *                         **逐族**有据处置，不能只处理其中几族。
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_SPECIAL_REFERENCE_SPECIALREFADV_H
#define XMATH_TESTS_UNIT_SPECIAL_REFERENCE_SPECIALREFADV_H

#include <stddef.h>
#include <stdint.h>

namespace xmrefadv {

/// 标称参照精度（位）——**≥ 200 位**（21 篇 §4.1 的 O1 强 oracle 口径）
constexpr int kRefPrec = 256;

/// 有相消的路径把工作精度提到此值
constexpr int kWorkPrec = 1024;

/**
 * **ULP 档位名**（11 篇 §2.1 的五档；**D-48 裁定：档位名不是公共 ABI 符号**）
 * @note **为什么定义在测试侧而不是公共头**：11 篇 §2.1 自述「档位写在头注释 +
 *       测试名里，**不进 ABI 符号名**」⇒ 若在公共头里给出枚举，每个档位就多一个
 *       ABI 条目（00 篇 §6.2 的 ABI 膨胀条款）⇒ **自相矛盾**。实测 `include/` 全树
 *       0 处 `XM_ULP_` ⇒ 公共面本来就没有它，**也不该有**。
 * @note **合法载体只有两个**：① 公共头的自然语言头注释；② **测试侧的定义**
 *       （本枚举）⇒ lint 的 L011 符号集合扫描 `include/ src/ tests/` 三棵树
 *       ⇒ 定义在测试侧即被判为"已定义" ⇒ 注释可以照常引用 `XM_ULP_ILLCOND`
 *       ⇒ **命名一致性保留、公共 ABI 零变更、lint 判据不需放宽**。
 * @note 档位值与 11 篇 §2.1 的枚举一一对应（0…4）。
 */
typedef enum XmRefUlpTier {
    XM_ULP_EXACT = 0,   /*!< 正确舍入（0–1 ULP；RLIBM 范式）*/
    XM_ULP_U10 = 1,     /*!< ≤ 1.0 ULP（SLEEF 命名法）*/
    XM_ULP_U35 = 2,     /*!< ≤ 3.5 ULP（SLEEF 命名法）*/
    XM_ULP_FAMILY = 3,  /*!< 族级默认档：良态特殊函数 2–8 ULP（21 篇 §4.4）*/
    XM_ULP_ILLCOND = 4  /*!< 病态输入：不设固定档，按条件数放大（21 篇 §4.4）*/
} XmRefUlpTier;

/// Bessel J_ν(x) 的参照
/// @param[in] nu 阶
/// @param[in] x  自变量（x > 0）
/// @return 正确舍入到 double 的值
double BesselJRef(double nu, double x);

/// 参照侧的"阶是否为整数"判定（判据侧用：区分良态区与 XM_ULP_ILLCOND 相消区）
/// @param[in] nu 阶
/// @return 1 = 整数阶；0 = 非整数阶
/// @note 判据侧需要这个判定来**分档**（整数阶 ⇒ 族档 8 ulp；非整数阶 ⇒
///       相消区 ⇒ 不判固定 N，改判误差界），但**不能**用被测实现的自报量 ⇒
///       由参照侧自己判（与参照的分派口径一致）。
int IsIntOrder(double nu);

/// Bessel Y_ν(x) 的参照
/// @note **rev10（2026-10-23）分派口径**：本参照**按区域**选取与被测实现
///       **公式互异**的那条路径（21 篇 §4.1 的"参照与被测不同源"纪律）：
///       ① 整数阶 ⇒ `mpfr_yn`（MPFR 内建；被测走 ν-正则级数 ⇒ 不同源）；
///       ② 一般阶且 x ≤ 3（或 x ≤ |ν|）⇒ **Schläfli 积分**（被测走反射式 ⇒ 不同源）；
///       ③ 一般阶且 3 < x < 60 ⇒ **反射式**（被测走 Schläfli 积分 ⇒ 不同源）；
///       ④ 一般阶且 x ≥ 60 ⇒ **Hankel 渐近**（被测走 Schläfli 积分 ⇒ 不同源）。
///       三条路径互相对账（见 `SelfCheckItems` 的第 ⑩–⑬ 项）⇒ 任一条写错都被另外两条抓住。
double BesselYRef(double nu, double x);

/// Bessel Y_ν(x) 的**反射路径相消放大因子**
/// @param[in] nu 阶（非整数）
/// @param[in] x  自变量（x > 0）
/// @return κ = (|cos(πν)·J_ν(x)| + |J_{−ν}(x)|) / |cos(πν)·J_ν(x) − J_{−ν}(x)|
/// @note **为什么需要它**：反射式的分子是两个相近量之差 ⇒ 其**相对**误差被
///       放大 κ 倍（κ = 中间量之和 / 分子）⇒ 病态区（XM_ULP_ILLCOND）的误差界
///       判据要拿它当"应有量级"的基线（21 篇 §4.4「按条件数放大」）。
/// @note 本值由**参照侧**（MPFR）独立算出 ⇒ 不依赖被测实现的自报量 ⇒ 可当判据。
double BesselYCondFactor(double nu, double x);

/// Bessel I_ν(x) 的参照
double BesselIRef(double nu, double x);

/// Bessel K_ν(x) 的参照
double BesselKRef(double nu, double x);

/// 超几何 1F1(a;b;x) 的参照
double Hyp1F1Ref(double a, double b, double x);

/// 超几何 2F1(a,b;c;x) 的参照（|x| < 1 的实值域）
double Hyp2F1Ref(double a, double b, double c, double x);

/// 超几何 2F2(a,b;c,d;x) 的参照
double Hyp2F2Ref(double a, double b, double c, double d, double x);

/// 完全椭圆积分 K(m) 的参照
double EllipticKRef(double m);

/// 完全椭圆积分 E(m) 的参照
double EllipticERef(double m);

/// 完全椭圆积分 Π(n,m) 的参照
double EllipticPiRef(double n, double m);

/// Carlson 对称形式 RF(x,y,z) 的参照
double CarlsonRFRef(double x, double y, double z);

/// Carlson 对称形式 RD(x,y,z) 的参照
double CarlsonRDRef(double x, double y, double z);

/// Carlson 对称形式 RJ(x,y,z,p) 的参照
double CarlsonRJRef(double x, double y, double z, double p);

/// 指数积分 Ei(x) 的参照
double EiRef(double x);

/// 指数积分 E1(x) 的参照
double E1Ref(double x);

/// 正弦积分 Si(x) 的参照
double SiRef(double x);

/// 余弦积分 Ci(x) 的参照
double CiRef(double x);

/// Fresnel 正弦积分 S(x) 的参照
double FresnelSRef(double x);

/// Fresnel 余弦积分 C(x) 的参照
double FresnelCRef(double x);

/// Riemann ζ(s) 的参照
double ZetaRef(double s);

/// Dirichlet η(s) 的参照
double EtaRef(double s);

/// Riemann–Siegel Z(t) 的参照
double RiemannSiegelZRef(double t);

/// Lambert W 的参照（branch：0 = 主支，−1 = −1 分支）
double LambertWRef(int branch, double x);

/// π 的参照
double ConstPiRef();

/// e 的参照
double ConstERef();

/// Euler–Mascheroni 常数 γ 的参照
double ConstEulerRef();

/// Catalan 常数 G 的参照
double ConstCatalanRef();

/// Glaisher–Kinkelin 常数 A 的参照
double ConstGlaisherRef();

/// 参照自身的可信度自检的**逐项**结果
typedef struct XmRefSelfCheckItem {
    const char* label;  ///< 项名（ASCII 短名；便于逐行打印）
    double relDiff;     ///< 该项的最大相对差（实测）
    double tol;         ///< 该项的上限（**按该项自己的数值机制**给定）
} XmRefSelfCheckItem;

/// 参照自身的可信度自检：把各条参照路径**互相对账**（级数 vs 求积 / vs MPFR
/// 内建 / vs 闭式恒等式），返回最大的相对差
/// @note **rev4 覆盖面**：① Bessel J 级数 vs `mpfr_jn` ② ζ 复数路径 vs 实数路径
///       ③ Appell 级数 vs Carlson–Legendre 恒等式 ④ Carlson 归一化自洽
///       ⑤ Glaisher vs 公开十进制值 ⑥ Y_{1/2} 闭式 **⑦ Ci / Ei / E1 级数 vs
///       求积路径**（新增；负责人 A-043 要求——此前这三条级数路径**无任何**
///       独立交叉校验 ⇒ Ci 的 2 倍缩放缺陷能长期潜伏）。
/// @note **rev7 覆盖面**：⑧ Π(n,0) vs 闭式 π/(2√(1−n))；⑨ Appell vs RJ 恒等式
///       在 n∈[0,1)×m 网格（含 m=0）⇒ 覆盖"m=0 时丢整条 n 依赖"那类缺陷。
/// @note 相对差在 **MPFR 精度**下判定（不经 double）⇒ 能查出远小于 1e−16 的偏差。
/// @note **上限是逐项的**（见 `SelfCheckItems`）：纯 MPFR 路径的项在 1e−40 量级，
///       **含 GL(32) 定义式求积的项（Carlson 族）只到 ~1e−16**（实测 4.5e−17，
///       被积函数有端点代数奇性 ⇒ GL 按代数速度收敛），对公开十进制串的项由那
///       28 位有效数字决定（~1e−28）。
/// @return 最大的相对差（**不是**一个统一阈值的判据；逐项判据见 `SelfCheckItems`）
double SelfCheckMaxRelDiff();

/// 参照自身的可信度自检（**逐项**结果）
/// @param[out] out     逐项结果数组（容量 maxItems）
/// @param[in]  maxItems 容量
/// @return 实际项数（当前 9 项）
/// @note **为什么必须逐项**：不同项的误差上限由**不同的数值机制**决定
///       （纯 MPFR 路径 / GL 求积的代数收敛 / 公开十进制串的有效位数）⇒
///       统一成一个阈，要么过松（放过真缺陷）要么过紧（被噪声打断）。
int SelfCheckItems(XmRefSelfCheckItem* out, int maxItems);

/// 常量真值的十进制串（MPFR **现算**，不是查表）
typedef enum XmRefConst {
    XM_REFC_PI = 0,      ///< π
    XM_REFC_E = 1,       ///< e
    XM_REFC_EULER = 2,   ///< Euler–Mascheroni 常数 γ
    XM_REFC_CATALAN = 3, ///< Catalan 常数 G
    XM_REFC_GLAISHER = 4 ///< Glaisher–Kinkelin 常数 A
} XmRefConst;

/// 取常量真值的十进制串（MPFR 现算）
/// @param[in]  which    常量（XmRefConst 之一）
/// @param[out] buf      输出缓冲（写入十进制串与结尾 '\0'）
/// @param[in]  cap      缓冲容量（字节）
/// @param[in]  decimals 小数位数（1..400）
/// @return 写入的字符数（不含结尾 '\0'）；参数非法时返回 0
/// @note **为什么需要它**：被测侧把常量的十进制真值串**写死在静态存储**里 ⇒ 只
///       对账 f64 视图的话，十进制串的后半段（几十位）就没人核 ⇒ 本函数给出参照
///       侧**现算**的十进制串，驱动据此逐字符比对。
/// @note Glaisher 的精度由 ζ′(2) 的 Euler–Maclaurin 截断决定（rev4 起用 N = 20000、
///       8 项修正 ⇒ 截断 ~1e−63）⇒ 其余四个常量由 MPFR 内建常量给出 ⇒ 满精度。
int ConstDigits(int which, char* buf, size_t cap, int decimals);

/// 常量十进制串的**数值**核对（"串正确到第 D 位小数"的严格含义）
/// @param[in]  which      常量（XmRefConst 之一）
/// @param[in]  digits     库内十进制串（被测侧静态存储）
/// @param[out] maxAbsDiff 与 MPFR 现算真值的绝对差（double 口径）
/// @param[out] decimals   串里的小数位数（由串解析得到）
/// @return 1 = 合格（|差| ≤ 10^(−decimals)）；0 = 不合格
/// @note **为什么不逐字符比对**：库内的串按**截断**印出（被测侧盒式头 R1），而
///       MPFR 的 `%.<d>Rf` 是**四舍五入** ⇒ 两者的末位必然不同（实测：π 在第 60 位
///       差 1、e 在第 60 位差 1）⇒ "逐字符一致"在该口径下**不可满足** ⇒ 判据侧
///       缺陷，不是被测侧缺陷。改成**数值口径**：把库内串解析成 MPFR 值，与现算真值
///       比，容差 = 10^(−小数位数)（截断/舍入的最大误差）—— **不放松任何一位**：
///       串错在第 D 位小数上 ⇒ 差 ≥ 10^(−D) ⇒ 必然判不合格。
int ConstDigitsCheck(int which, const char* digits, double* maxAbsDiff, int* decimals);

} /* namespace xmrefadv */

#endif /* XMATH_TESTS_UNIT_SPECIAL_REFERENCE_SPECIALREFADV_H */
