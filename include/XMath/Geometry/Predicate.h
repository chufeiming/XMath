/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Predicate.h
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   四个鲁棒谓词的契约面：orient2d / orient3d / incircle / inSphere
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **谓词的结论是"符号"，不是一个 double**（`txt/XMath/14_L10计算几何设计.md
 *      §2.1`）：几何算法（凸包 / Delaunay / 点在多边形内）的正确性几乎全部压在
 *      "这个点在三角形内还是外"这类**判定**上。若谓词只返回 double，调用方无法
 *      区分"确定是 0"与"算出来接近 0"⇒ 本层的返回值因此是一个**带可判定性的
 *      符号**（`XmPredicateResult`），而不是一个裸实数。
 *
 *      **符号正确 ≠ 数值正确，两个承诺必须分开**（14 篇 §1.4 / §4.9）：本入口的
 *      `sign` 是**精确结论**（可证明），但 `err` 描述的是**判据幅度**的近似误差
 *      ——调用方据此构造出来的交点坐标仍然是近似的。头注释写死这一点，是为了让
 *      调用方不要把"符号精确"误读成"坐标精确"。
 *
 *      **Shewchuk 原文不处理上溢 / 下溢**（14 篇 §1.4 / §4.3）：本层因此**自建**
 *      指数范围检查（输入坐标的二进制指数须落在 [-142, 201]），越界时返回
 *      `XM_CERT_INCONCLUSIVE` + `XM_GEOM_FLAG_EXPO_OUT_OF_RANGE` ⇒ **诚实不判定**，
 *      绝不返回可能错的符号。展开算术内核是**实现手段**（本层内部），不外泄为
 *      公共 API（14 篇 §1.3）。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound、XmCert）、core/status（XmStatus）
 *  导出:   XmPoint2、XmPoint3、XmGeomSign、XmPredicateResult、
 *          XM_GEOM_FLAG_FAST_PATH、XM_GEOM_FLAG_EXACT_FALLBACK、
 *          XM_GEOM_FLAG_DEGENERATE、XM_GEOM_FLAG_EXPO_OUT_OF_RANGE、
 *          XM_GEOM_FLAG_BOUNDED_ONLY、XM_GEOM_FLAG_UNRESOLVED、
 *          XmGeometry_Orient2d、XmGeometry_Orient3d、XmGeometry_InCircle、
 *          XmGeometry_InSphere
 *  不变量: ① 出参 out 非空且 out->structSize == sizeof(XmPredicateResult) 时才写；
 *          ② cert == XM_CERT_INCONCLUSIVE ⇒ sign 恒为 XM_GEOM_SIGN_UNKNOWN
 *          （"不知道"绝不与"恰好为零"混用）；③ 失败路径不写 out（22 篇 §3.1）；
 *          ④ sign 有效时恒为精确符号（cert == XM_CERT_EXACT）
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 鲁棒谓词契约面）
 *============================================================================*/
#ifndef XMATH_GEOMETRY_PREDICATE_H
#define XMATH_GEOMETRY_PREDICATE_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 平面点（坐标为 f64 档）。[STABLE]
 * @note 值类型：按值传递/按值返回，调用方无需管理寿命。
 * @note **去重按位型相等**（14 篇 §4.6）：`-0.0` 与 `+0.0` 位型不同 ⇒ 本库视之为
 *       **两个不同点**；任何按数值相等（`==`）的去重都会把二者合并 ⇒ 破坏位级
 *       可复现承诺（03 篇 §6）。
 */
typedef struct XmPoint2 {
    double x;  ///< 第一坐标
    double y;  ///< 第二坐标
} XmPoint2;

/**
 * @brief 三维点（坐标为 f64 档）。[STABLE]
 * @note 值类型：按值传递/按值返回，调用方无需管理寿命。
 * @note 去重口径同 XmPoint2（按位型相等，非浮点相等）。
 */
typedef struct XmPoint3 {
    double x;  ///< 第一坐标
    double y;  ///< 第二坐标
    double z;  ///< 第三坐标
} XmPoint3;

/**
 * @brief 判据的符号（四态）。[STABLE]
 * @note `XM_GEOM_SIGN_UNKNOWN` **不等于** `XM_GEOM_SIGN_ZERO`：前者是"判不出"，
 *       后者是"判据精确为零"（共线 / 共圆 / 重合）。这是本层最重要的一条区分
 *       （03 篇 §4.1 的同源问题）。
 */
typedef enum XmGeomSign {
    XM_GEOM_SIGN_NEG    = -1,  ///< 负号（判据为负）
    XM_GEOM_SIGN_ZERO   = 0,   ///< 零（判据**精确**为零：共线 / 共圆 / 重合）
    XM_GEOM_SIGN_POS    = 1,   ///< 正号
    XM_GEOM_SIGN_UNKNOWN = 2   ///< **不可判定**；仅当 cert == XM_CERT_INCONCLUSIVE 时合法
} XmGeomSign;

/// 快速路径即已定号（未进入精确回退）
#define XM_GEOM_FLAG_FAST_PATH 0x0001u
/// 走了精确展开回退（快速路径未能定号）
#define XM_GEOM_FLAG_EXACT_FALLBACK 0x0002u
/// 检出退化（判据精确为零：共线 / 共圆 / 重合）
#define XM_GEOM_FLAG_DEGENERATE 0x0004u
/// 输入指数超出安全范围 [-142, 201]（14 篇 §4.3）
#define XM_GEOM_FLAG_EXPO_OUT_OF_RANGE 0x0008u
/// 球 / 区间后端给出有界但非精确的结论
#define XM_GEOM_FLAG_BOUNDED_ONLY 0x0010u
/// 内部一致性自检未通过 ⇒ 本次**诚实不判定**（宁可报不知道，也不给可能错的符号）
#define XM_GEOM_FLAG_UNRESOLVED 0x0020u

/**
 * @brief 谓词结论（符号 + 可判定性 + 幅度误差界）。[STABLE]
 * @note **调用方必须填 `structSize = sizeof(XmPredicateResult)`**：库据此知道调用方
 *       能看见多少字段（23 篇 §2.1 的版本化机制）。
 * @note `reserved` 是**布局稳定**手段（固定 `sizeof`），**不承载版本语义**；
 *       调用方必须置 0，库不得依赖其内容（22 篇 §2.1）。
 * @note `err` 描述的是**判据幅度**（|det|）的误差上界，**不是**符号的误差——符号
 *       一旦有效就是精确的（03 篇 §4：同一函数里两者可以不同档）。
 */
typedef struct XmPredicateResult {
    uint32_t  structSize;  ///< 调用方必须填 sizeof(XmPredicateResult)
    XmGeomSign sign;       ///< 符号；cert != XM_CERT_INCONCLUSIVE 时有效
    XmCert    cert;        ///< 可判定性（03 篇 §4）；反映**符号结论**的可判定性
    XmErrBound err;        ///< 判据幅度的误差界（|det| 的绝对误差上界）
    uint32_t  flags;       ///< 标志位；见 XM_GEOM_FLAG_*
    int64_t   exactOps;    ///< 精确回退所用的展开分量数；0 = 未回退
    uint8_t   reserved[8]; ///< 保留；必须置 0
} XmPredicateResult;

/**
 * @brief 二维定向谓词：判 c 位于有向直线 a→b 的哪一侧。[STABLE]
 * @param[in]  a   第一个点（只读）
 * @param[in]  b   第二个点（只读）
 * @param[in]  c   待判点（只读）
 * @param[out] out 谓词结论（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成（结论见 out：可能是 EXACT，也可能是 INCONCLUSIVE）。
 * @retval XM_BAD_PARAM  指针为空、structSize 不匹配，或坐标含 NaN / ±Inf。
 * @note **符号约定（方向已写死，反向是几何库最常见的互操作 bug）**：
 *       `sign > 0` ⟺ **c 在 a→b 的左侧**（即 a→b→c 逆时针）；`sign < 0` ⟺ c 在右侧；
 *       `sign == 0` ⟺ a、b、c **精确共线**（退化）。
 * @note **符号是精确结论**：`cert == XM_CERT_EXACT` 时 `sign` 可直接用作拓扑判据。
 * @note `err.abs` 是**判据幅度**（|det|）的绝对误差上界；按 D-22 裁定的有效上界
 *       = max(abs, rel × |value|)，本入口的 rel 恒为 0 ⇒ 有效上界 = abs。
 * @note **何时会返回 INCONCLUSIVE**：① 输入坐标的二进制指数超出 [-142, 201]
 *       （此时 flags 含 XM_GEOM_FLAG_EXPO_OUT_OF_RANGE）；② 内部一致性自检未通过
 *       （flags 含 XM_GEOM_FLAG_UNRESOLVED）。**绝不在这些情形下返回错误符号。**
 * @note 退化（精确共线 / 点重合）是**结论**而非错误：返回 XM_OK、sign = ZERO、
 *       flags 含 XM_GEOM_FLAG_DEGENERATE。
 * @warning 符号精确**不等于**后续构造出的坐标精确（14 篇 §4.9）：调用方用本入口
 *          判拓扑、用构造入口取坐标，两者分开承诺。
 * @see XmGeometry_Orient3d, XmGeometry_InCircle
 */
XmStatus XmGeometry_Orient2d(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c,
                              XmPredicateResult* out);

/**
 * @brief 三维定向谓词：判 d 位于平面 abc 的哪一侧。[STABLE]
 * @param[in]  a   第一个点（只读）
 * @param[in]  b   第二个点（只读）
 * @param[in]  c   第三个点（只读）
 * @param[in]  d   待判点（只读）
 * @param[out] out 谓词结论（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成（结论见 out）。
 * @retval XM_BAD_PARAM  指针为空、structSize 不匹配，或坐标含 NaN / ±Inf。
 * @note **符号约定（方向已写死）**：判据为 `det[a−d; b−d; c−d]`。`sign > 0` ⟺
 *       **d 位于平面 abc 的"下方"**（按 (b−a)×(c−a) 定向的法向负侧）；`sign < 0`
 *       ⟺ d 在上方；`sign == 0` ⟺ 四点**精确共面**（退化）。
 * @note 误差来源分类（03 篇 §3.2）：E1 舍入（快速路径的单次舍入）+ E2 消去
 *       （近共面时的相消放大）——后者由 `err.abs` 如实放大。
 * @note **何时会返回 INCONCLUSIVE**：输入指数越界或内部自检未通过（同上）。
 * @see XmGeometry_Orient2d, XmGeometry_InSphere
 */
XmStatus XmGeometry_Orient3d(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                              const XmPoint3* d, XmPredicateResult* out);

/**
 * @brief 共圆谓词：判 d 相对 abc 三点外接圆的位置。[STABLE]
 * @param[in]  a   第一个点（只读）
 * @param[in]  b   第二个点（只读）
 * @param[in]  c   第三个点（只读）
 * @param[in]  d   待判点（只读）
 * @param[out] out 谓词结论（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成（结论见 out）。
 * @retval XM_BAD_PARAM  指针为空、structSize 不匹配，或坐标含 NaN / ±Inf。
 * @note **符号约定（方向已写死）**：判据为 Shewchuk 的 4×4 行列式。**当 a、b、c
 *       逆时针时**，`sign > 0` ⟺ **d 严格在 abc 的外接圆内**；`sign < 0` ⟺ 在圆外；
 *       `sign == 0` ⟺ **四点精确共圆**（退化）。a、b、c 顺时针时符号整体反号
 *       （本入口**不做朝向归一**，返回的是代数符号）。
 * @note 四点共圆时剖分**不唯一**：本层按输入点索引的字典序做确定性 tie-break
 *       （14 篇 §4.7）⇒ 同一输入集的结果唯一且逐位可复现。
 * @note **何时会返回 INCONCLUSIVE**：输入指数越界或内部自检未通过（同上）。
 * @see XmGeometry_InSphere, XmGeometry_Orient2d
 */
XmStatus XmGeometry_InCircle(const XmPoint2* a, const XmPoint2* b, const XmPoint2* c,
                              const XmPoint2* d, XmPredicateResult* out);

/**
 * @brief 共球谓词：判 e 相对 abcd 四点外接球的位置。[STABLE]
 * @param[in]  a   第一个点（只读）
 * @param[in]  b   第二个点（只读）
 * @param[in]  c   第三个点（只读）
 * @param[in]  d   第四个点（只读）
 * @param[in]  e   待判点（只读）
 * @param[out] out 谓词结论（失败时不写；调用方须先填 out->structSize）
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成（结论见 out）。
 * @retval XM_BAD_PARAM  指针为空、structSize 不匹配，或坐标含 NaN / ±Inf。
 * @note **符号约定（方向已写死）**：判据为 Shewchuk 的 5×5 行列式。**当 a、b、c、d
 *       构成右手系时**，`sign > 0` ⟺ **e 严格在 abcd 的外接球内**；`sign < 0` ⟺
 *       在球外；`sign == 0` ⟺ **五点精确共球**（退化）。
 * @note 输入指数的安全范围 [-142, 201] **由本谓词决定**（其余三个谓词的范围宽得多）
 *       ——出处：「`01_研究/02 篇 §L10`」误差保证行。
 * @note **何时会返回 INCONCLUSIVE**：输入指数越界或内部自检未通过（同上）。
 * @see XmGeometry_InCircle, XmGeometry_Orient3d
 */
XmStatus XmGeometry_InSphere(const XmPoint3* a, const XmPoint3* b, const XmPoint3* c,
                              const XmPoint3* d, const XmPoint3* e, XmPredicateResult* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_GEOMETRY_PREDICATE_H */
