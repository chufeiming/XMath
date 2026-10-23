/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Bounding.h
 *  模块:   geometry（L10 计算几何） / bounding（包围体）
 *  职责:   轴对齐包围盒、最小包围球、PCA 方向 OBB 的契约面
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **三个包围体承诺的强度各不相同，不可混为一谈**（`txt/XMath/
 *      14_L10计算几何设计.md §4.8`）：AABB 是**精确**的（逐分量取极值，无算术
 *      误差）；最小包围球是**精确最小**（Welzl 支撑集算法，经典算法）；OBB 只是
 *      **PCA 方向近似**，**明确不承诺最小体积** ⇒ 头注释必须写"非最小体积"。
 *
 *      **最小包围球必须处理"3 点支撑"的三种形态**（14 篇 §4.8）：支撑集退化为
 *      2 点（直径）或 3 点（外接圆）；**3 点情形若三角形为钝角，最小球由 2 点
 *      支撑**（过三点的外接圆不是最小球）—— 这是经典 bug 点，不是优化项。
 *
 *      **随机化必须换成定种子伪随机置换**（14 篇 §4.8）：Welzl 的期望复杂度依赖
 *      随机化，但真随机会破坏"位级可复现"承诺（03 篇 §6.1）⇒ 本层用**固定种子
 *      的确定性伪随机置换**替代 ⇒ 期望复杂度同阶，而结果逐位可复现。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/predicate（XmPoint3）、core/status、core/precision
 *  导出:   XmAabb、XmSphere、XmObb、XmGeometry_Aabb、XmGeometry_MinEnclosingSphere、
 *          XmGeometry_Obb
 *  不变量: ① 失败路径不写出参（22 篇 §3.1）；② 成功路径 err 恒被写入；
 *          ③ 最小包围球的半径恒 >= 0；④ OBB 的 axes 恒为正交行向量（行主序 3x3）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev3  补登 `@retval XM_OOM`（最小包围球的层内工作副本分配失败
 *                       ⇒ 可报告为 XM_OOM，**不**进程终止；28 篇 D-45 ③ / 25 篇 §3）
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 包围体契约面）
 *      2026-10-21  rev2  补"精确最小只在精确算术下成立"的口径（1e-12 相对容差、
 *                     条件数放大未计入 err；与 OBB 方向误差同口径）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_BOUNDING_H
#define XMATH_GEOMETRY_BOUNDING_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Geometry/Predicate.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 轴对齐包围盒。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmAabb)`**（版本化机制）。
 * @note **空盒约定**（14 篇 §4.8）：点集为空时返回 `empty = 1`，且 `lo[k] > hi[k]`
 *       （约定为 `+DBL_MAX` / `-DBL_MAX`）⇒ 调用方以 `empty` 判空，**不得**把
 *       空盒当正常盒使用。
 * @note `reserved` 是**布局稳定**手段（固定 `sizeof`），调用方必须置 0。
 */
typedef struct XmAabb {
    uint32_t structSize;  ///< 调用方必须填 sizeof(XmAabb)
    double   lo[3];        ///< 下界（各轴最小值）
    double   hi[3];        ///< 上界（各轴最大值）
    uint8_t  empty;        ///< 1 = 空点集（lo > hi 的空盒约定）
    uint8_t  reserved[7];  ///< 保留；必须置 0
} XmAabb;

/**
 * @brief 球（最小包围球的结果载体）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmSphere)`**（版本化机制）。
 * @note `radius >= 0`；空点集的退化结果为中心原点、半径 0 的点球。
 */
typedef struct XmSphere {
    uint32_t structSize;  ///< 调用方必须填 sizeof(XmSphere)
    double   center[3];    ///< 球心
    double   radius;       ///< 半径；>= 0
    uint8_t  reserved[8];  ///< 保留；必须置 0
} XmSphere;

/**
 * @brief 有向包围盒（OBB）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmObb)`**（版本化机制）。
 * @note **非最小体积**：本层只做 **PCA 方向**的 OBB，**不承诺**最小体积
 *       （14 篇 §1.2 明确不做 OBB 的全局优化）。
 * @note `axes` 是**行主序 3×3**，三行为**正交单位向量**（右手系，det = +1）。
 */
typedef struct XmObb {
    uint32_t structSize;    ///< 调用方必须填 sizeof(XmObb)
    double   center[3];      ///< 中心
    double   axes[9];        ///< 三个正交单位轴（行主序 3x3）
    double   halfExtents[3]; ///< 三个半长；>= 0
    uint8_t  reserved[8];    ///< 保留；必须置 0
} XmObb;

/**
 * @brief 计算点集的轴对齐包围盒（AABB）。[STABLE]
 * @param[in]  points     输入点集（只读）
 * @param[in]  pointCount 输入点数
 * @param[out] out        包围盒（失败时不写；调用方须先填 out->structSize）
 * @param[out] err        误差界（失败时不写；成功时恒被写入）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         计算成功。
 * @retval XM_BAD_PARAM 指针为空、pointCount 为负，或坐标含 NaN / ±Inf。
 * @note **AABB 是精确的**：逐分量取输入坐标的极值，无算术运算 ⇒ `err` 恒为
 *       {0, 0}，`cert` 为 XM_CERT_EXACT（03 篇 §3.1：两者皆 0 只表示"精确"）。
 * @note 空点集 ⇒ 返回**空盒**（`empty = 1`，`lo > hi`），**不得崩溃**。
 * @see XmGeometry_MinEnclosingSphere, XmGeometry_Obb
 */
XmStatus XmGeometry_Aabb(const XmPoint3* points, int64_t pointCount, XmAabb* out,
                          XmErrBound* err);

/**
 * @brief 计算点集的**最小**包围球（Welzl 支撑集算法）。[STABLE]
 * @param[in]  points     输入点集（只读）
 * @param[in]  pointCount 输入点数
 * @param[out] out        最小包围球（失败时不写；调用方须先填 out->structSize）
 * @param[out] err        误差界（失败时不写；成功时恒被写入）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         计算成功。
 * @retval XM_BAD_PARAM 指针为空、pointCount 为负，或坐标含 NaN / ±Inf。
 * @retval XM_OOM       层内工作副本（与点数成正比）分配失败；**不写任何出参**
 *                        （22 篇 §3.1）。
 * @note **承诺"精确最小"**：球半径不大于任何三点外接圆半径（支撑集语义），不是
 *       近似最小（14 篇 §4.8）。
 * @note **"精确最小"的成立条件**（与 OBB 的方向误差**同口径**，都是浮点近似量、
 *       不谎称可证精确）：该承诺只在**精确算术**下严格成立；本实现的"点在球内"
 *       用 **1e-12 相对容差**做浮点比较，且**条件数放大未计入 `err`** ⇒ 本层承诺
 *       的是"支撑集语义下的最小"，不是可证精确的最小性。
 * @note **支撑集的四种形态**（3D 的最小包围球；14 篇 §4.8 的 2D 描述在 3D
 *       需推广）：1 点（半径 0）、2 点（直径）、3 点（三角形所在平面内的**外接
 *       圆盘**，且**三角形为钝角时最小球改由 2 点支撑** —— 过三点的外接圆不是最
 *       小球，这是经典 bug 点）、4 点（四面体的**外接球**）。
 * @note **坐标是近似值**：支撑点的精确比较用本层谓词完成，但球心/半径由普通
 *       浮点算出 ⇒ `err` 如实回报（E1 舍入 + E2 消去），`cert` 为
 *       XM_CERT_UNVERIFIED（**最小性按支撑集语义成立，坐标不是**）。
 * @note **确定性**：使用**固定种子**的伪随机置换替代真随机 ⇒ 同一输入两次运行
 *       结果逐位一致（03 篇 §6.1）。
 * @note 空点集 ⇒ 退化为原点处半径 0 的点球（空集语义明确，不崩溃）。
 * @see XmGeometry_Aabb, XmGeometry_Obb
 */
XmStatus XmGeometry_MinEnclosingSphere(const XmPoint3* points, int64_t pointCount,
                                        XmSphere* out, XmErrBound* err);

/**
 * @brief 计算点集的 **PCA 方向**有向包围盒（OBB）。[STABLE]
 * @param[in]  points     输入点集（只读）
 * @param[in]  pointCount 输入点数
 * @param[out] out        OBB（失败时不写；调用方须先填 out->structSize）
 * @param[out] err        误差界（失败时不写；成功时恒被写入）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         计算成功。
 * @retval XM_BAD_PARAM 指针为空、pointCount 为负，或坐标含 NaN / ±Inf。
 * @note **非最小体积**：方向取自点云协方差矩阵的主轴，**不承诺**最小体积
 *       （14 篇 §1.2 明确不做 OBB 的全局优化）。
 * @note **退化点云的补齐规则**（14 篇 §4.8）：协方差秩不足时主轴方向不确定 ⇒
 *       本层按**固定规则**补齐（零特征值方向取与已选轴最不平行的坐标轴），并把
 *       三个轴的符号归一（最大分量取正）⇒ 结果**不依赖**任意基的选择，逐位可复现。
 * @note **坐标是近似值**：协方差与特征分解均为浮点运算 ⇒ `err` 如实回报，
 *       `cert` 为 XM_CERT_UNVERIFIED。
 * @note 空点集 ⇒ 退化为原点处零半长的 OBB（空集语义明确，不崩溃）。
 * @see XmGeometry_Aabb, XmGeometry_MinEnclosingSphere
 */
XmStatus XmGeometry_Obb(const XmPoint3* points, int64_t pointCount, XmObb* out,
                         XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_BOUNDING_H */
