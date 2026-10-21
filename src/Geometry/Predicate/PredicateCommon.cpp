/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   PredicateCommon.cpp
 *  模块:   geometry（L10 计算几何） / predicate（鲁棒谓词）
 *  职责:   三段结构共用骨架：快速路径 → 退化检测 → 精确回退的分派与标志位
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **三段结构是本层的主结构**（`txt/XMath/14_L10计算几何设计.md §4.1`）：
 *      ① 快速路径（近似行列式 + **严格**误差界）⇒ 绝大多数输入零额外开销；
 *      ② 退化检测（精确展开下判据恰为 0 ⇒ 共线 / 共圆 / 重合）；
 *      ③ 精确回退（完整展开算术 ⇒ 符号**精确**）。
 *
 *      **为什么把"走了哪一段"写进 flags**：调用方常需要知道"这次判据是否走了
 *      昂贵路径"（批量求交的性能分析）⇒ `flags` + `exactOps` 让**回退比例**
 *      可观测（14 篇 §4.2 的 B-17 指标口径：以 **API 调用**为分母）。
 *
 *      **不可判定不是失败**（03 篇 §4.1）：本函数恒返回 XM_OK；不可判定时
 *      `sign` 必须是 `XM_GEOM_SIGN_UNKNOWN`、`cert` 必须是 `XM_CERT_INCONCLUSIVE`
 *      ——**绝不**用"近似为零"冒充"精确为零"。
 *------------------------------------------------------------------------------
 *  依赖:   geometry/internal/geometrycommon（层内共用基元）、
 *          geometry/internal/expansion（展开算术内核）
 *  导出:   RunPredicateStages
 *  不变量: ① 返回时 cert == XM_CERT_INCONCLUSIVE ⇒ sign == XM_GEOM_SIGN_UNKNOWN；
 *          ② cert == XM_CERT_EXACT ⇒ sign ∈ {NEG, ZERO, POS}（符号精确）；
 *          ③ flags 恒含且仅含本层定义的位；④ err.abs 恒为近似值的绝对误差上界
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（L10-T1：L10 计算几何首批 —— 谓词三段骨架）
 *============================================================================*/
#include "Geometry/Internal/XmI_GeometryCommon.h"

#include <cmath>

namespace xm::geom {

XmStatus RunPredicateStages(XmPredicateResult* out, double approxVal, double approxErr,
                             ExactPredicateFn exact, void* ctx)
{
    /* ① 快速路径：|近似值| **严格**大于误差界 ⇒ 近似值的符号即真值的符号。
     * 严格不等号是必须的：|近似值| == 误差界时真值仍可能为零 ⇒ 落到精确回退。 */
    if (Xm_IsFinite(approxVal) && Xm_IsFinite(approxErr) &&
        (std::fabs(approxVal) > approxErr)) {
        out->sign = (approxVal > 0.0) ? XM_GEOM_SIGN_POS : XM_GEOM_SIGN_NEG;
        out->cert = XM_CERT_EXACT;
        out->err.abs = approxErr;
        out->err.rel = 0.0;
        out->flags = XM_GEOM_FLAG_FAST_PATH;
        out->exactOps = 0;
        return XM_OK;
    }

    /* ②③ 精确回退：展开算术给出精确符号（0 = 精确零 ⇒ 退化）。 */
    const int sign = exact(ctx);
    const ExactCtx* ectx = static_cast<const ExactCtx*>(ctx);
    const int64_t ops = (ectx != nullptr) ? ectx->exactOps : 0;

    if (sign == 2) {
        /* 精确回退自身不可判定（容量溢出 / 自洽自检不过 / 分量非有限）
         * ⇒ **诚实不判定**：宁可报"不知道"，也不给可能错的符号。 */
        out->sign = XM_GEOM_SIGN_UNKNOWN;
        out->cert = XM_CERT_INCONCLUSIVE;
        out->err.abs = approxErr;
        out->err.rel = 0.0;
        out->flags = XM_GEOM_FLAG_UNRESOLVED;
        out->exactOps = ops;
        return XM_OK;
    }

    out->sign = (sign > 0) ? XM_GEOM_SIGN_POS : ((sign < 0) ? XM_GEOM_SIGN_NEG : XM_GEOM_SIGN_ZERO);
    out->cert = XM_CERT_EXACT;
    out->err.abs = approxErr;
    out->err.rel = 0.0;
    out->flags = XM_GEOM_FLAG_EXACT_FALLBACK;
    if (sign == 0) {
        /* 退化是**结论**不是错误（14 篇 §5）：精确为零 ⇒ 共线 / 共圆 / 重合。 */
        out->flags |= XM_GEOM_FLAG_DEGENERATE;
    }
    out->exactOps = ops;
    return XM_OK;
}

}  // namespace xm::geom
