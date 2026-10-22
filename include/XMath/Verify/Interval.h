/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Interval.h
 *  模块:   verify（横切-V 可验证计算） / interval（区间算术）
 *  职责:   区间（闭区间）的运算、包含关系与**有向舍入**原语
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **有向舍入是本层存在的理由**：区间算术的全部价值是"结果一定被包含"，
 *      而"被包含"只有在**下界向下舍入、上界向上舍入**时才成立。若用最近舍入
 *      （round-to-nearest）冒充有向舍入，区间会丢掉真值 ⇒ 这条价值整个失效。
 *      本层的**默认路径**用 `nextafter` 的安全界（一次向下 / 一次向上各挪一个
 *      ULP）⇒ 区间宽度 <= 2 ULP，且**不依赖进程的舍入模式**（可并发、可逐位
 *      复现，16 篇 §4.5 第 2 条与 §4.10）。
 *
 *      **依赖问题必须诚实登记**（16 篇 §4.5 第 1 条）：`x − x` 的区间是
 *      `[−r, r]` 而不是 `[0, 0]` ⇒ 本层**不承诺**给出紧的界，只承诺"区间包含
 *      真值"。任何把区间当"精确答案"用的调用方都会踩到这一条。
 *
 *      **有向舍入的方向可被外部观测**（16 篇 §6 锚点 5）：默认路径的结果在两种
 *      进程舍入模式下**逐位相同**，且 `RoundDown(y) <= y <= RoundUp(y)` 恒成立
 *      ——这两条是本层"舍入方向没写反"的机械判据。
 *
 *      ⚠ **「有向」不等于「紧」**：默认路径是 `nextafter` 的**保守一格**
 *      （`RoundDown(1.0) = 0.99999999999999989`，**不是** `1.0`）⇒ 公共头的
 *      `@brief` 已按"保守界"表述（负责人实测后订正，见 26 篇 A-099）⇒
 *      调用方**不得**把这两个入口当「规范化到 f64 网格」用。
 *------------------------------------------------------------------------------
 *  依赖:   verify/contract（XmCertResult / XmSign）、core/precision、core/status
 *  导出:   XmInterval、XmIntervalRelation、XmVerify_IntervalAdd、
 *          XmVerify_IntervalSub、XmVerify_IntervalMul、XmVerify_IntervalDiv、
 *          XmVerify_IntervalSqrt、XmVerify_IntervalExp、XmVerify_IntervalLog、
 *          XmVerify_IntervalSin、XmVerify_IntervalCos、XmVerify_IntervalContains、
 *          XmVerify_IntervalIntersect、XmVerify_IntervalHull、
 *          XmVerify_RoundDown、XmVerify_RoundUp
 *  不变量: ① 成功路径 `out->lo <= out->hi` 且结果区间**包含**真值；
 *          ② 失败路径不写 `out` 与 `res` 的任何字段；
 *          ③ res->empty == 1 ⇒ `out` 未被写入（定义域外 / 无界）；
 *          ④ XmVerify_RoundDown(x) <= x <= XmVerify_RoundUp(x) 恒成立
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#ifndef XMATH_VERIFY_INTERVAL_H
#define XMATH_VERIFY_INTERVAL_H

#include "XMath/Verify/Contract.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 闭区间：真值必定落在 [lo, hi] 内
/// @note 语义是**包含**（16 篇 §2.1）；空区间**不用** `lo > hi` 隐式表达，
///       而是用结果容器的 `empty` 标志显式表达（16 篇 §4.5 第 4 条）
typedef struct XmInterval {
    double lo;  ///< 下界；<= hi
    double hi;  ///< 上界
} XmInterval;

/// 区间关系判定结果（包含关系与交集是否为空）
/// @note 关系判定是**精确**的（不是近似比较）⇒ `err` 恒为 `{0, 0}`
typedef struct XmIntervalRelation {
    uint32_t structSize;   ///< 调用方必须填 sizeof(XmIntervalRelation)
    uint8_t  contains;     ///< 1 = inner 完全落在 outer 内（精确判定）
    uint8_t  empty;        ///< 1 = 两区间的交集为空
    uint8_t  reserved[6];  ///< 保留；必须置 0
    XmErrBound err;        ///< 恒为 {0, 0}：关系判定是精确的
} XmIntervalRelation;

/**
 * @brief 区间加法（结果区间包含真值之和的所有可能值）。[STABLE]
 * @param[in]  a    左操作数区间。
 * @param[in]  b    右操作数区间。
 * @param[out] out  结果区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、端点为 NaN 或 `lo > hi`。
 * @note 端点分别**向下 / 向上**舍入（默认路径用 `nextafter` 安全界）⇒ 宽度 <= 2 ULP。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**。
 * @see XmVerify_RoundDown(), XmVerify_IntervalSub()
 */
XmStatus XmVerify_IntervalAdd(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res);

/**
 * @brief 区间减法（结果区间包含真值之差的所有可能值）。[STABLE]
 * @param[in]  a    被减区间。
 * @param[in]  b    减区间。
 * @param[out] out  结果区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 下界取 `a.lo − b.hi`、上界取 `a.hi − b.lo`，各自向外舍入。
 * @note **依赖问题**：`x − x` 的结果区间不是 `{0, 0}` 而是 `[−r, r]`（16 篇
 *       §4.5 第 1 条）——这是区间算术的固有性质，不是缺陷。
 * @see XmVerify_IntervalAdd()
 */
XmStatus XmVerify_IntervalSub(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res);

/**
 * @brief 区间乘法（结果区间包含真值之积的所有可能值）。[STABLE]
 * @param[in]  a    左操作数区间。
 * @param[in]  b    右操作数区间。
 * @param[out] out  结果区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 四个端点积取极值后向外舍入（覆盖符号翻转的所有组合）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**。
 * @see XmVerify_IntervalDiv()
 */
XmStatus XmVerify_IntervalMul(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res);

/**
 * @brief 区间除法（结果区间包含真值之商的所有可能值）。[STABLE]
 * @param[in]  a    被除区间。
 * @param[in]  b    除区间。
 * @param[out] out  结果区间；成功时写入；**除区间含 0 时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`b` 不含 0 时 `out` 有效。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **除区间含 0 不是失败**：返回 XM_OK 且 `res->cert == XM_CERT_INCONCLUSIVE`、
 *       `res->empty == 1` ⇒ `out` 未被写入（16 篇 §4.5 第 3 条：不得返回
 *       `[−inf, +inf]` 冒充结果）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**；分母趋零 ⇒ **E2 消去**放大。
 * @see XmVerify_IntervalMul()
 */
XmStatus XmVerify_IntervalDiv(const XmInterval* a, const XmInterval* b, XmInterval* out,
                               XmCertResult* res);

/**
 * @brief 区间平方根（结果区间包含真值平方根的所有可能值）。[STABLE]
 * @param[in]  a    操作数区间。
 * @param[out] out  结果区间；成功时写入；**区间含负数时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；区间全在非负半轴时 `out` 有效。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **区间含负数不是失败**：返回 XM_OK 且 `res->cert == XM_CERT_INCONCLUSIVE`、
 *       `res->empty == 1` ⇒ `out` 未被写入（16 篇 §4.5 第 3 条）。
 * @note 平方根用**区间牛顿迭代 + 有向舍入**求界 ⇒ 界极紧。
 * @see XmVerify_IntervalExp()
 */
XmStatus XmVerify_IntervalSqrt(const XmInterval* a, XmInterval* out, XmCertResult* res);

/**
 * @brief 区间指数（结果区间包含真值自然指数的所有可能值）。[STABLE]
 * @param[in]  a    操作数区间。
 * @param[out] out  结果区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @retval XM_NUMERIC    结果溢出（真值超出 f64 量程）⇒ 失败路径不写 `out`/`res`。
 * @note 指数单调增 ⇒ 端点求值即可给出包围。
 * @note 内核是**层内自研**的区间级数（不调用系统 libm 的超越函数，03 篇 §6.2）。
 * @see XmVerify_IntervalLog()
 */
XmStatus XmVerify_IntervalExp(const XmInterval* a, XmInterval* out, XmCertResult* res);

/**
 * @brief 区间自然对数（结果区间包含真值自然对数的所有可能值）。[STABLE]
 * @param[in]  a    操作数区间。
 * @param[out] out  结果区间；成功时写入；**区间含非正数时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；区间全在正半轴时 `out` 有效。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **区间含非正数不是失败**：返回 XM_OK 且 `res->cert == XM_CERT_INCONCLUSIVE`、
 *       `res->empty == 1` ⇒ `out` 未被写入。
 * @note 内核是**层内自研**的 atanh 级数（含 ln2 的带界常量）。
 * @see XmVerify_IntervalExp()
 */
XmStatus XmVerify_IntervalLog(const XmInterval* a, XmInterval* out, XmCertResult* res);

/**
 * @brief 区间正弦（结果区间包含真值正弦的所有可能值）。[STABLE]
 * @param[in]  a    操作数区间。
 * @param[out] out  结果区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 正弦非单调 ⇒ 按 2π 的倍数把区间**分裂成单调段**后逐段求端点取包络
 *       （16 篇 §4.5 第 3 条）。
 * @note 归约用的 π 是**带界的量**（16 篇 §4.1.1），其宽度计入结果区间。
 * @see XmVerify_IntervalCos()
 */
XmStatus XmVerify_IntervalSin(const XmInterval* a, XmInterval* out, XmCertResult* res);

/**
 * @brief 区间余弦（结果区间包含真值余弦的所有可能值）。[STABLE]
 * @param[in]  a    操作数区间。
 * @param[out] out  结果区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note 与正弦同构：分裂成单调段后逐段求端点取包络。
 * @see XmVerify_IntervalSin()
 */
XmStatus XmVerify_IntervalCos(const XmInterval* a, XmInterval* out, XmCertResult* res);

/**
 * @brief 区间包含关系判定（`inner` 是否完全落在 `outer` 内）。[STABLE]
 * @param[in]  outer  外区间。
 * @param[in]  inner  内区间。
 * @param[out] rel    关系判定结果；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         判定完成。
 * @retval XM_BAD_PARAM  出参为空、`rel->structSize` 不匹配或输入非法。
 * @note 判据是 `outer.lo <= inner.lo && inner.hi <= outer.hi`（16 篇 §4.5 第 4 条）；
 *       这是**精确**判定，不含误差 ⇒ `rel->err` 恒为 `{0, 0}`。
 * @see XmVerify_IntervalIntersect()
 */
XmStatus XmVerify_IntervalContains(const XmInterval* outer, const XmInterval* inner,
                                   XmIntervalRelation* rel);

/**
 * @brief 区间交集（结果区间包含同时落在两个区间内的所有真值）。[STABLE]
 * @param[in]  a    左区间。
 * @param[in]  b    右区间。
 * @param[out] out  交集区间；成功时写入；**交集为空时不写**。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note **交集为空用显式标志表达**（`res->empty == 1`），**不用** `lo > hi` 隐式
 *       表达（16 篇 §4.5 第 4 条）⇒ 此时 `out` 未被写入。
 * @see XmVerify_IntervalHull()
 */
XmStatus XmVerify_IntervalIntersect(const XmInterval* a, const XmInterval* b, XmInterval* out,
                                     XmCertResult* res);

/**
 * @brief 区间的最小包含区间（hull）。[STABLE]
 * @param[in]  a    左区间。
 * @param[in]  b    右区间。
 * @param[out] out  hull 区间；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配或输入非法。
 * @note hull 是**精确**的端点取极值 ⇒ 无需吸收舍入（端点直接取自输入）。
 * @see XmVerify_IntervalIntersect()
 */
XmStatus XmVerify_IntervalHull(const XmInterval* a, const XmInterval* b, XmInterval* out,
                                XmCertResult* res);

/**
 * @brief 向下取界：返回 `x` 的**保守下界** —— `nextafter(x, −inf)`，即**严格小于**
 *        `x` 的最近 f64。[STABLE]
 * @param[in]  x   待取界的实数（NaN 判坏参数；±Inf 原样返回）。
 * @param[out] out  向下取界的结果；成功时写入，失败时不写。
 * @param[out] err  误差上界；成功时写入，恒为 `{0, 0}`。⚠ **这里的 `err` 描述的是
 *                  「返回值本身的表示精确性」**（返回的是精确可表示的 f64，故无表示
 *                  误差），**不是** `|out − x|`——本入口返回的是**界**而不是 `x` 的
 *                  近似值 ⇒ `err` 全 0 **不**意味着「`out` 与 `x` 相等」。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         取界完成。
 * @retval XM_BAD_PARAM  出参为空或 `x` 为 NaN。
 * @note **默认路径的实现**：`nextafter(x, −inf)`（16 篇 §4.5 第 2 条）⇒ **不依赖
 *       进程的舍入模式**，可并发调用、逐位可复现（16 篇 §4.10）。
 * @note ⚠ **本入口返回的是「保守界」，不是「紧界」**：对**可表示的** `x`，本路径返回的
 *       是 `x` 的**前一格**（实测 `x = 1.0` ⇒ `out = 0.99999999999999989`，差 1 ULP）
 *       ⇒ **不要**把本入口当「规范化到 f64 网格」用。
 * @note **为什么保守一格是必需的、且不是缺陷**：被取界的对象常常是某个 double
 *       表达式结果 `d`，而它与**真值**最多差半个 ULP ⇒ 真值的下界无法只由 `d` 求出
 *       ⇒ `nextafter` 一格正是覆盖该半个 ULP 的**最小**保守步长 ⇒ 区间包含性
 *       （"真值必落在区间内"）正是靠这一步成立的 ⇒ 改紧会让区间**变窄到可能不含真值**。
 * @note 零与无穷的边界已单独处理：`x = 0` ⇒ `out = 0`、`x = −0` ⇒ `out = −0`
 *       （**不**向外长出次正规数）；`x = +inf` ⇒ `out = DBL_MAX`（`+inf` 不在 f64 网格上
 *       ⇒ 向下最近的可表示有限值是 `DBL_MAX`）；`x = −inf` ⇒ `out = −inf`。
 * @note 与 `fesetround` 受控紧界路径的差别：本路径宽 <= 1 ULP 但**线程安全**；
 *       紧界路径更窄却改变进程级全局状态（16 篇 §4.5 第 2 条）。
 * @see XmVerify_RoundUp()
 */
XmStatus XmVerify_RoundDown(double x, double* out, XmErrBound* err);

/**
 * @brief 向上取界：返回 `x` 的**保守上界** —— `nextafter(x, +inf)`，即**严格大于**
 *        `x` 的最近 f64。[STABLE]
 * @param[in]  x   待取界的实数（NaN 判坏参数；±Inf 原样返回）。
 * @param[out] out  向上取界的结果；成功时写入，失败时不写。
 * @param[out] err  误差上界；成功时写入，恒为 `{0, 0}`。⚠ **这里的 `err` 描述的是
 *                  「返回值本身的表示精确性」**（返回的是精确可表示的 f64，故无表示
 *                  误差），**不是** `|out − x|`——本入口返回的是**界**而不是 `x` 的
 *                  近似值 ⇒ `err` 全 0 **不**意味着「`out` 与 `x` 相等」。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         取界完成。
 * @retval XM_BAD_PARAM  出参为空或 `x` 为 NaN。
 * @note **默认路径的实现**：`nextafter(x, +inf)` ⇒ **不依赖进程的舍入模式**。
 * @note ⚠ **本入口返回的是「保守界」，不是「紧界」**：对**可表示的** `x`，本路径返回的
 *       是 `x` 的**后一格**（实测 `x = 1.0` ⇒ `out = 1.0000000000000002`，差 1 ULP）
 *       ⇒ **不要**把本入口当「规范化到 f64 网格」用。理由同 `XmVerify_RoundDown()`。
 * @note 零与无穷的边界已单独处理：`x = 0` ⇒ `out = 0`、`x = −0` ⇒ `out = −0`
 *       （**不**向外长出次正规数）；`x = −inf` ⇒ `out = −DBL_MAX`；`x = +inf` ⇒ `out = +inf`。
 * @see XmVerify_RoundDown()
 */
XmStatus XmVerify_RoundUp(double x, double* out, XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_INTERVAL_H */
