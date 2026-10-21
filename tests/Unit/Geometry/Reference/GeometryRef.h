/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   GeometryRef.h
 *  模块:   tests/Unit/Geometry/Reference（L10 谓词的 O1 逐点对账）
 *  职责:   MPFR（高精度）参照：四个谓词的**精确**符号与误差界覆盖判定
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照的精度不是"越多越好"，而是"够用才有意义"**：本层的判据在最坏情形
 *      下（insphere 的 5×5 行列式、输入指数跨度可达 343 位）的**精确值**需要约
 *      2000 位尾数才能逐位表示 ⇒ 精度不足时 MPFR 会在中途舍入，把"精确零"
 *      变成"极小非零" ⇒ 对账会出现**假不一致**（参照自身出错，不是被测出错）。
 *      故取 8192 位：在本层的指数安全范围 [-142, 201] 内，每一次乘加都**精确**
 *      ⇒ 参照给出的符号就是数学真值的符号。
 *
 *      **参照与被测走两条独立的算法路径**（这是本参照存在的全部理由）：参照取
 *      **字面的齐次行列式**（orient2d = 3×3 `[x y 1]`、orient3d = 4×4
 *      `[x y z 1]`、incircle = 4×4 `[x y (x²+y²) 1]`、insphere = 5×5
 *      `[x y z (x²+y²+z²) 1]`），被测取**平移 + 提升**的代数式 ⇒ 两者在
 *      **结构上**不同：被测若把判据写错（例如用了与 5×5 不相等的混合式），
 *      参照会立刻报不一致 ⇒ 这正是"强 oracle"（21 篇 §4.1）要的效果。
 *
 *      **误差界的核对也走参照**：BoundCovers* 在 MPFR 里精确比较
 *      `|双精度近似值 − 精确值| <= 界` ⇒ 不用"把精确值转成 double 再比"的
 *      近似做法（那会把参照自身的舍入混进判据）。
 *------------------------------------------------------------------------------
 *  依赖:   XMath/Geometry/Predicate.h（被测契约面）
 *  导出:   xmref::kRefPrecBits、xmref::SignOrient2d、xmref::SignOrient3d、
 *          xmref::SignInCircle、xmref::SignInSphere、xmref::ApproxOrient2d、
 *          xmref::ApproxOrient3d、xmref::ApproxInCircle、xmref::ApproxInSphere、
 *          xmref::BoundCoversOrient2d、xmref::BoundCoversOrient3d、
 *          xmref::BoundCoversInCircle、xmref::BoundCoversInSphere、
 *          xmref::PowerSignInSphere
 *  不变量: ① 参照一律用 MPFR 算，不引用被测实现的任何内部量；
 *          ② 参照的符号与被测的符号不一致时，**不一致数必须被计数并报出**
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 谓词精确参照）
 *      2026-10-21  rev2  参照改用**字面齐次行列式**（与被测的平移式结构独立）
 *                      并新增外接球"幂"语义参照 PowerSignInSphere
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_GEOMETRY_REFERENCE_GEOMETRYREF_H
#define XMATH_TESTS_UNIT_GEOMETRY_REFERENCE_GEOMETRYREF_H

#include "XMath/Geometry/Predicate.h"

namespace xmref {

/// 参照工作精度（位）：8192 位 ⇒ 在指数安全范围内每次乘加都精确
constexpr long kRefPrecBits = 8192;

/// orient2d 的**精确**符号（参照）：-1 / 0 / +1
int SignOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c);

/// orient3d 的**精确**符号（参照）：-1 / 0 / +1
int SignOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d);

/// incircle 的**精确**符号（参照）：-1 / 0 / +1
int SignInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, const XmPoint2* d);

/// insphere 的**精确**符号（参照）：-1 / 0 / +1
int SignInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                 const XmPoint3* e);

/// orient2d 的**双精度**近似值（与被测实现的快速路径同构、独立书写）
double ApproxOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c);

/// orient3d 的**双精度**近似值（与被测实现的快速路径同构、独立书写）
double ApproxOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d);

/// incircle 的**双精度**近似值（与被测实现的快速路径同构、独立书写）
double ApproxInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, const XmPoint2* d);

/// insphere 的**双精度**近似值（与被测实现的快速路径同构、独立书写）
double ApproxInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                      const XmPoint3* e);

/// 误差界覆盖判定：|approx − 精确值| <= bound 是否成立（MPFR 内精确比较）
bool BoundCoversOrient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c, double approx,
                         double bound);

/// 误差界覆盖判定：orient3d
bool BoundCoversOrient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                         const XmPoint3* d, double approx, double bound);

/// 误差界覆盖判定：incircle
bool BoundCoversInCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c,
                         const XmPoint2* d, double approx, double bound);

/// 误差界覆盖判定：insphere
bool BoundCoversInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                         const XmPoint3* d, const XmPoint3* e, double approx, double bound);

/// 外接球"幂"的符号（**语义**参照）：power = |e−o|² − R²（o、R 为 abcd 的外接球）
/// @return -1 = e 在球内；0 = e 在球面上；+1 = e 在球外；3 = 外接球不存在
///         （a、b、c、d 共面 ⇒ 球心无解 ⇒ 本参照不可用，调用方须跳过该样本）
/// @note 这条参照**不依赖任何行列式**（走"解 3×3 线性方程组 + 比距离"）⇒ 与
///       SignInSphere 的行列式路线**结构独立** ⇒ 可交叉验证符号约定本身。
int PowerSignInSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c, const XmPoint3* d,
                      const XmPoint3* e);

}  // namespace xmref

#endif /* XMATH_TESTS_UNIT_GEOMETRY_REFERENCE_GEOMETRYREF_H */
