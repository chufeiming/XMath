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
 *          ④ XmVerify_RoundDown(x) <= x <= XmVerify_RoundUp(x) 恒成立；
 *          ⑤ XmVerify_IntervalContains 成功路径 `rel->cert == XM_CERT_EXACT`
 *             （精确判定，不跨零）
 *          ⑥ res->degraded ∈ {0, 1}：1 = 本次结果由兜底/退化路径产出（见
 *             `XmCertResult` 的字段说明与 28 篇 D-107）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-24  rev2  `XmIntervalRelation` 增补 `XmCert cert` 字段（插在 `empty`
 *                   之后、`reserved` 之前；`reserved[6]` → `reserved[2]`）：**事由** =
 *                   03 篇 §8 范式 1 第 3 条把"区间判定"逐字点名为**必须**带 `XmCert`
 *                   的判定类，范式 9 条件①明文禁止"用复合出参规避第 1 条与第 3 条"
 *                   ⇒ 同头同族两套口径（兄弟入口 `XmVerify_IntervalIntersect` /
 *                   `XmVerify_IntervalHull` / `XmVerify_IntervalAdd` 全用含 `cert` 的
 *                   `XmCertResult*`）必须收敛；**依据** = 03 篇 §8 范式 1 第 3 条 +
 *                   范式 9 条件① + 23 篇 §4 纪律 8（可判定性同步）+ 负责人裁定
 *                   （契约审计 V1-005）。⚠ **ABI 变更但布局逐位保真**：`sizeof`
 *                   （32）与 `offsetof(err)`（16）**不变**（static_assert 钉死），
 *                   `reserved` 的**字节数**由 6 变 2 ⇒ 旧二进制调用方按 6 字节置 0
 *                   会**侵入 `cert` 字段 4 字节**（已登记的 ABI 破坏点）。
 *      2026-10-25  rev5  **正弦 / 余弦的 `@note` 措辞订正**（28 篇 D-102）：原措辞
 *                   「按 **2π 的倍数**把区间分裂成单调段」与实现**不符**——实现的
 *                   分裂点是**极值点**（正弦取 `π/2+kπ`、余弦取 `kπ`，函数值**精确
 *                   为 ±1**），且按 2π 分裂**得不到**单调段 ⇒ 改为写明分裂点的确切
 *                   位置、**退化语义**（分裂点超上限 ⇒ 退回平凡界 `[-1,1]`）与**归属
 *                   不可判定时的保守处置**（并入该 ±1）⇒ **只改注释 ⇒ 公共 API 签名
 *                   与 ABI 零漂移**；**未新增任何失败码**（退化仍返回 `XM_OK`——平凡
 *                   界是**正确**的界，不是失败）。
 *      2026-10-25  rev6  **区间正弦 / 区间余弦补 `res->degraded` 的 `@note`**
 *                   （28 篇 D-107）：兜底 / 退化路径（平凡界 `[-1,1]`；或分裂点归属
 *                   不可判定时的保守并入）⇒ `res->degraded == 1` ⇒ 结果仍含真值但
 *                   不携带真包络信息。★ **纯注释变更**（`degraded` 字节取自
 *                   `XmCertResult` 的 `reserved[3]` ⇒ `sizeof` 与各 offset 不变 ⇒
 *                   ABI 基线只需因**字段名**变化而由负责人重生成）。
 *============================================================================*/
#ifndef XMATH_VERIFY_INTERVAL_H
#define XMATH_VERIFY_INTERVAL_H

#include "XMath/Verify/Contract.h"

#include <stddef.h>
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
/// @note **逐字段语义**（03 篇 §8 范式 9 条件③）：`cert` 回答"**能不能判定**"，
///       `err` 回答"**包围有多宽**"——二者**不是同一个量**（本入口两者都恒定：
///       `cert` 恒为 `XM_CERT_EXACT`，`err` 恒为 `{0, 0}`）
typedef struct XmIntervalRelation {
    uint32_t structSize;   ///< 调用方必须填 sizeof(XmIntervalRelation)
    uint8_t  contains;     ///< 1 = inner 完全落在 outer 内（精确判定）
    uint8_t  empty;        ///< 1 = 两区间的交集为空
    XmCert    cert;        ///< 可判定性结论（03 篇 §4 四态）；本入口恒为 XM_CERT_EXACT
    uint8_t  reserved[2];  ///< 保留；必须置 0
    XmErrBound err;        ///< 恒为 {0, 0}：关系判定是精确的
} XmIntervalRelation;

#if defined(__cplusplus)
/* ★ **布局冻结断言**（23 篇 §4 纪律 2）：`cert` 字段是**插进去的**（不是尾部追加），
 *   因此"插进去之后布局仍与旧版逐位一致"这件事**必须**由编译期断言钉死，不能靠
 *   人的记忆 —— 否则某次"顺手把 `reserved` 改大 1 字节"就会静默改变 `sizeof`
 *   与 `err` 的偏移 ⇒ 旧二进制调用方的 `err` 读到的将是别的字段。
 *   ⚠ 这几个数字是 **ABI 基线**（改前实测：`sizeof`=32、`err`@16），不是"随便挑的"。 */
static_assert(sizeof(XmIntervalRelation) == 32,
              "XmIntervalRelation: sizeof 必须是 32（ABI 冻结项；改动即破坏 ABI 基线）");
static_assert(offsetof(XmIntervalRelation, err) == 16,
              "XmIntervalRelation: offsetof(err) 必须是 16（ABI 冻结项；改动即破坏 ABI 基线）");
static_assert(offsetof(XmIntervalRelation, cert) == 8,
              "XmIntervalRelation: offsetof(cert) 必须是 8（布局冻结项）");
static_assert(offsetof(XmIntervalRelation, reserved) == 12,
              "XmIntervalRelation: offsetof(reserved) 必须是 12（布局冻结项）");
static_assert(sizeof(((XmIntervalRelation*)nullptr)->reserved) == 2,
              "XmIntervalRelation: reserved 必须是 2 字节（布局冻结项）");
#endif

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
 * @note 正弦非单调 ⇒ 把区间**分裂成单调段**（分裂点取 `π/2 + kπ`，即正弦的极值点，
 *       其函数值**精确为 ±1**）后**逐段求端点取包络**（16 篇 §4.5 第 3 条）。
 * @note **退化语义**：分裂点数量超过上限时**退回平凡界** `[-1, 1]`（`|sin| <= 1` 是
 *       数学事实）⇒ 结果**永远正确**，但此时**不承诺更紧**（16 篇 §7.5 第 5 条）。
 * @note **π 的带界宽度**（16 篇 §4.1.1）可能使某个分裂点"是否落在区间内"**不可判定**
 *       ⇒ 此时**保守并入**该分裂点的 ±1（多算一次极值只让界变宽，不会丢真值）。
 * @note ★ **`res->degraded`（28 篇 D-107）**：本入口的兜底 / 退化路径（平凡界
 *       `[-1,1]`；或分裂点归属不可判定时的保守并入）⇒ `res->degraded == 1`
 *       ⇒ 结果**仍然包含真值**（不会给错值），但**不携带真包络信息** ⇒ 调用方
 *       据此判断「结果可信但很宽」；正常路径 ⇒ `res->degraded == 0`。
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
 * @note 与正弦同构：分裂成单调段（分裂点取 `kπ`，即余弦的极值点，其函数值**精确为
 *       ±1**）后逐段求端点取包络；退化语义与"归属不可判定"的处置同正弦。
 * @note ★ **`res->degraded`（28 篇 D-107）**：退化语义同正弦 ⇒ 兜底 / 退化路径
 *       ⇒ `res->degraded == 1`；正常路径 ⇒ `res->degraded == 0`。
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
 * @note **可判定性（`rel->cert`）恒为 `XM_CERT_EXACT`**：判定只比较区间端点的
 *       大小关系，**不跨零**、不含误差 ⇒ **不会**返回 `XM_CERT_INCONCLUSIVE`
 *       （03 篇 §4 四态；23 篇 §4 纪律 8 的等价要求是写明"何时会返回"，此处是
 *       **写明"不会"**）。
 * @note **逐字段语义**（03 篇 §8 范式 9 条件③）：`rel->cert` 回答"**能不能判定**"
 *       （恒为 `XM_CERT_EXACT`），`rel->err` 回答"**包围有多宽**"（恒为 `{0, 0}`）
 *       ——二者**不是同一个量**。
 * @note 失败路径**不写 `rel` 的任何字节**（含 `cert`）：调用方拿到的仍是它自己
 *       放进来的内容（22 篇 §3.1）。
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
