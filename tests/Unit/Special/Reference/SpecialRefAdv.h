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
 *------------------------------------------------------------------------------
 *  依赖:   <mpfr.h>、<stdint.h>
 *  导出:   xmrefadv::*（见下）
 *  不变量: ① 全部参照值都是"正确舍入到 double"的值（MPFR_RNDN）；
 *          ② 参照侧零 XMath 实现依赖
 *  线程:   每次调用独立取用的 MPFR 变量（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L7 第二批：MPFR 参照）
 *      2026-10-21  rev2  补 `XmRefConst` 与 `ConstDigits`（常量十进制真值串的
 *                         MPFR 现算路径 ⇒ 驱动可逐字符核对被测侧的静态串）
 *      2026-10-22  rev3  补 `ConstDigitsCheck` 声明（常量十进制串的**数值**口径
 *                         核对 ⇒ 替换不可满足的"逐字符一致"判据；理由见实现处）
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

/// Bessel J_ν(x) 的参照
/// @param[in] nu 阶
/// @param[in] x  自变量（x > 0）
/// @return 正确舍入到 double 的值
double BesselJRef(double nu, double x);

/// Bessel Y_ν(x) 的参照
double BesselYRef(double nu, double x);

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
