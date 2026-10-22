/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   DenseOutput.cpp
 *  模块:   numeric（L6 数值方法） / ode（稠密输出）
 *  职责:   三次 Hermite 稠密输出状态的分配、写入与求值
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 只保存「最后一步」的稠密输出**：每步都保留稠密输出要多存 4n 个
 *      双精度数，而调用方通常只关心终点附近的取值 ⇒ 本实现只持有最后一步的
 *      状态，头注释写明「求值时刻须落在最后一步的时间跨度内」。
 *
 *      **R2 稠密输出是三次 Hermite（端点值 + 端点导数）**：插值误差 O(h⁴)，
 *      且**步内最大误差出现在步中**（端点处插值值恒等于端点值）⇒ 步内取值的
 *      精度劣于步端，这是本族**唯一可承诺的**结论（10 篇 §4.6）。
 *
 *      **R3 内存只走 XmMem**：01 篇 §5 禁裸 new/delete ⇒ 状态与四个分量缓冲
 *      全部经 `XmMem_Alloc` / `XmMem_Free`，创建失败时逐块释放。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、core/mem、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::OdeDenseCreate、OdeDenseDestroy、OdeDenseSet、OdeDenseEval
 *  不变量: OdeDenseEval 的输出在步两端恒等于端点值（Hermite 基函数的边界性质）
 *  线程:   reentrant（状态由调用方独占；不同求解互不共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加分量数上界判红（分配量有
 *                      可证上界且 size_t 乘法不溢出）；移除未使用的 <vector>
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include "XMath/Core/Mem.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"


namespace xm {
namespace numeric {

XmStatus OdeDenseCreate(int64_t n, void** state)
{
    if ((state == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：四块分量缓冲的分配量是 4n 个 double ⇒ 上界先判红
     * ⇒ 分配量有可证上界（且 `n * sizeof(double)` 不会溢出 size_t）⇒ 分配失败
     * 走 `XmMem_Alloc` 的 NULL 路径 ⇒ 返回 XM_OOM（25 篇 §3、22 篇 §3.1：
     * 失败不写出参）。唯一调用方 `XmNumeric_SolveOde` 已按 7n 判过一次。 */
    if (n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return XM_BAD_PARAM;
    }
    void* raw = nullptr;
    XmStatus st = XmMem_Alloc(sizeof(OdeDenseState), &raw);
    if (st != XM_OK) {
        return st;
    }
    OdeDenseState* s = static_cast<OdeDenseState*>(raw);
    s->t0 = 0.0;
    s->h = 0.0;
    s->n = n;
    s->y0 = nullptr;
    s->f0 = nullptr;
    s->y1 = nullptr;
    s->f1 = nullptr;
    /* 四个分量缓冲：步首/步末的值与导数 */
    double* blocks[4] = {nullptr, nullptr, nullptr, nullptr};
    for (int32_t k = 0; k < 4; ++k) {
        void* buf = nullptr;
        st = XmMem_Alloc(static_cast<size_t>(n) * sizeof(double), &buf);
        if (st != XM_OK) {
            for (int32_t j = 0; j < k; ++j) {
                XmMem_Free(blocks[j]);
            }
            XmMem_Free(s);
            return st;
        }
        blocks[k] = static_cast<double*>(buf);
    }
    s->y0 = blocks[0];
    s->f0 = blocks[1];
    s->y1 = blocks[2];
    s->f1 = blocks[3];
    *state = s;
    return XM_OK;
}

void OdeDenseDestroy(void* state)
{
    if (state == nullptr) {
        return;
    }
    OdeDenseState* s = static_cast<OdeDenseState*>(state);
    XmMem_Free(s->y0);
    XmMem_Free(s->f0);
    XmMem_Free(s->y1);
    XmMem_Free(s->f1);
    XmMem_Free(s);
}

void OdeDenseSet(void* state, double t0, double h, const double* y0, const double* f0,
                 const double* y1, const double* f1)
{
    if (state == nullptr) {
        return;
    }
    OdeDenseState* s = static_cast<OdeDenseState*>(state);
    s->t0 = t0;
    s->h = h;
    const int64_t n = s->n;
    for (int64_t i = 0; i < n; ++i) {
        s->y0[i] = y0[i];
        s->f0[i] = f0[i];
        s->y1[i] = y1[i];
        s->f1[i] = f1[i];
    }
}

XmStatus OdeDenseEval(const void* state, double t, double* y)
{
    if ((state == nullptr) || (y == nullptr)) {
        return XM_BAD_PARAM;
    }
    const OdeDenseState* s = static_cast<const OdeDenseState*>(state);
    if ((s->n < 1) || (s->y0 == nullptr) || (s->h == 0.0)) {
        return XM_BAD_PARAM;
    }
    const double s01 = (t - s->t0) / s->h;
    if (!(s01 >= 0.0) || !(s01 <= 1.0)) {
        return XM_DOMAIN;
    }
    const double s2 = s01 * s01;
    const double s3 = s2 * s01;
    /* 三次 Hermite 基函数 */
    const double b00 = (2.0 * s3) - (3.0 * s2) + 1.0;
    const double b10 = s3 - (2.0 * s2) + s01;
    const double b01 = (-2.0 * s3) + (3.0 * s2);
    const double b11 = s3 - s2;
    for (int64_t i = 0; i < s->n; ++i) {
        const double v = (b00 * s->y0[i]) + (b10 * s->h * s->f0[i]) + (b01 * s->y1[i]) +
                         (b11 * s->h * s->f1[i]);
        if (!Xm_IsFinite(v)) {
            return XM_NUMERIC;
        }
        y[i] = v;
    }
    return XM_OK;
}

XmStatus OdeDenseErrBound(const void* state, double t, double* bound)
{
    if ((state == nullptr) || (bound == nullptr)) {
        return XM_BAD_PARAM;
    }
    const OdeDenseState* s = static_cast<const OdeDenseState*>(state);
    if ((s->n < 1) || (s->y0 == nullptr) || (s->h == 0.0)) {
        return XM_BAD_PARAM;
    }
    const double s01 = (t - s->t0) / s->h;
    if (!(s01 >= 0.0) || !(s01 <= 1.0)) {
        return XM_DOMAIN;
    }
    const double s2 = s01 * s01;
    const double s3 = s2 * s01;
    const double b00 = (2.0 * s3) - (3.0 * s2) + 1.0;
    const double b10 = s3 - (2.0 * s2) + s01;
    const double b01 = (-2.0 * s3) + (3.0 * s2);
    const double b11 = s3 - s2;
    double mag = 0.0;
    for (int64_t i = 0; i < s->n; ++i) {
        mag += (std::fabs(b00 * s->y0[i]) + std::fabs(b10 * s->h * s->f0[i])) +
               (std::fabs(b01 * s->y1[i]) + std::fabs(b11 * s->h * s->f1[i]));
    }
    /* E1：四项各一次乘加 + 三次求和 ⇒ γ₈ 量级 */
    *bound = GammaK(8) * mag;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
