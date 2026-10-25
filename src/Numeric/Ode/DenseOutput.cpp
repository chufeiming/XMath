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
 *
 *      **R4 两种形态共用一个状态，按 `kind` 分派**：① 三次 Hermite（RK45 路径，
 *      4 个数据块）；② **DOP853 的 7 阶连续延拓**（8 个数据块：C₁…C₈）。分派
 *      放在**求值与误差界**两处 ⇒ 调用方（`Solve.cpp` / `Dop853.cpp` / 事件定位）
 *      不必知道形态。⚠ 新字段**追加在 `OdeDenseState` 尾部** ⇒ `Events.cpp`
 *      （事件定位，只读 `t0`/`h`/`n`/`y0`）**一字未改**。
 *
 *      **R5 失败路径不写调用方出参（22 篇 §3.1；P2 型整改）**：逐分量插值在循环里
 *      推进，一旦某分量的插值值非有限就返回 `XM_NUMERIC` ⇒ 若在循环里就写调用方的
 *      `y`，失败时调用方读到的是**半成品**（前若干分量是新值、其余是旧值）⇒
 *      调用方分不清「读到半成品」与「读到旧值」⇒ 故循环里写**状态自带的工作区**
 *      （`scratch`，长度 n，与数据块同走 `XmMem`），**全部算完、确认不会再失败后
 *      一次性提交**到 `y`。工作区是状态的一部分、**不是**调用方出参 ⇒ 中途失败
 *      写它不违反 22 篇 §3.1。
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
 *      2026-10-24  rev4  W-K1（DOP853）：增「7 阶连续延拓」形态（8 个数据块）
 *                      ⇒ 状态带 `kind` 标签；求值与误差界按形态分派；RK45 的
 *                      Hermite 形态行为不变
 *      2026-10-25  rev5  W-N6a（22 篇 §3.1 P2 型整改）：状态增 `scratch` 工作区
 *                      （1 块 n 元，与数据块同走 XmMem）⇒ 求值先写工作区、全部算完
 *                      才一次性提交到调用方的 `y` ⇒ 失败（XM_NUMERIC）时 `y` 保持
 *                      调用方原值（不再留半成品）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include "XMath/Core/Mem.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include "../Internal/XmI_Numeric.h"


namespace xm {
namespace numeric {

namespace {

/// 稠密输出形态：三次 Hermite（RK45 路径）
constexpr int32_t kKindHermite = 0;

/// 稠密输出形态：DOP853 的 7 阶连续延拓
constexpr int32_t kKindDop853 = 1;

} /* namespace */

XmStatus OdeDenseCreate(int64_t n, void** state)
{
    /* Hermite 形态（RK45 路径）；DOP853 路径走 OdeDenseCreateKind(n, 1, …) */
    return OdeDenseCreateKind(n, kKindHermite, state);
}

XmStatus OdeDenseCreateKind(int64_t n, int32_t kind, void** state)
{
    if ((state == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    if ((kind != kKindHermite) && (kind != kKindDop853)) {
        return XM_BAD_PARAM;
    }
    /* D-45 ①「有界分配」：分量缓冲的分配量是（4 或 8）n 个 double ⇒ 上界先判红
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
    s->kind = kind;
    s->t0 = 0.0;
    s->h = 0.0;
    s->n = n;
    s->y0 = nullptr;
    s->f0 = nullptr;
    s->y1 = nullptr;
    s->f1 = nullptr;
    s->c5 = nullptr;
    s->c6 = nullptr;
    s->c7 = nullptr;
    s->c8 = nullptr;
    s->scratch = nullptr;
    /* 分量缓冲：Hermite 4 块；DOP853 的 7 阶连续延拓 8 块；**末块是求值工作区**
     * （盒式头 R5：求值的工作区，与数据块同走 XmMem） */
    const int32_t nDataBlocks = (kind == kKindHermite) ? 4 : 8;
    const int32_t nBlocks = nDataBlocks + 1;
    double* blocks[9] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                          nullptr};
    for (int32_t k = 0; k < nBlocks; ++k) {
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
    if (nDataBlocks == 8) {
        s->c5 = blocks[4];
        s->c6 = blocks[5];
        s->c7 = blocks[6];
        s->c8 = blocks[7];
    }
    s->scratch = blocks[nDataBlocks];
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
    XmMem_Free(s->c5);
    XmMem_Free(s->c6);
    XmMem_Free(s->c7);
    XmMem_Free(s->c8);
    XmMem_Free(s->scratch);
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

void OdeDenseSet7(void* state, double t0, double h, const double* src)
{
    if ((state == nullptr) || (src == nullptr)) {
        return;
    }
    OdeDenseState* s = static_cast<OdeDenseState*>(state);
    if (s->kind != kKindDop853) {
        return;  /* 形态不符 ⇒ 不写（避免把 8n 的源写进 4n 的块） */
    }
    s->t0 = t0;
    s->h = h;
    const int64_t n = s->n;
    for (int64_t i = 0; i < n; ++i) {
        s->y0[i] = src[i];                  /* C₁ = 步首值 */
        s->f0[i] = src[n + i];              /* C₂ = y₁ − y₀ */
        s->y1[i] = src[(2 * n) + i];        /* C₃ = h·f₀ − (y₁ − y₀) */
        s->f1[i] = src[(3 * n) + i];        /* C₄ */
        s->c5[i] = src[(4 * n) + i];        /* C₅ */
        s->c6[i] = src[(5 * n) + i];        /* C₆ */
        s->c7[i] = src[(6 * n) + i];        /* C₇ */
        s->c8[i] = src[(7 * n) + i];        /* C₈ */
    }
}

XmStatus OdeDenseEval(void* state, double t, double* y)
{
    if ((state == nullptr) || (y == nullptr)) {
        return XM_BAD_PARAM;
    }
    /* 状态**可写**：求值会用到状态自带的工作区 `scratch`（盒式头 R5） */
    OdeDenseState* s = static_cast<OdeDenseState*>(state);
    if ((s->n < 1) || (s->y0 == nullptr) || (s->h == 0.0)) {
        return XM_BAD_PARAM;
    }
    /* 求值工作区（盒式头 R5）：缺失 ⇒ 判坏参数（在写任何出参之前） */
    if (s->scratch == nullptr) {
        return XM_BAD_PARAM;
    }
    const double s01 = (t - s->t0) / s->h;
    if (!(s01 >= 0.0) || !(s01 <= 1.0)) {
        return XM_DOMAIN;
    }
    if (s->kind == kKindDop853) {
        /* DOP853 的 7 阶连续延拓：y = C₁ + s·(C₂ + s₁·(C₃ + s·(C₄ + s₁·CONPAR)))，
         * 其中 CONPAR = C₅ + s·(C₆ + s₁·(C₇ + s·C₈))（源实现的 CONTD8） */
        if ((s->c5 == nullptr) || (s->c6 == nullptr) || (s->c7 == nullptr) || (s->c8 == nullptr)) {
            return XM_BAD_PARAM;
        }
        const double s1 = 1.0 - s01;
        for (int64_t i = 0; i < s->n; ++i) {
            const double conpar =
                s->c5[i] + (s01 * (s->c6[i] + (s1 * (s->c7[i] + (s01 * s->c8[i])))));
            const double v = s->y0[i] +
                             (s01 * (s->f0[i] + (s1 * (s->y1[i] + (s01 * (s->f1[i] + (s1 * conpar)))))));
            if (!Xm_IsFinite(v)) {
                /* 失败点：工作区里已有半成品，但**调用方的 `y` 一个元素都没写**
                 * ⇒ 调用方保持调用方原值（22 篇 §3.1）。 */
                return XM_NUMERIC;
            }
            s->scratch[i] = v;
        }
        /* ── 提交点：此处之后没有任何可失败的调用 ⇒ 一次性写入调用方出参 ── */
        for (int64_t i = 0; i < s->n; ++i) {
            y[i] = s->scratch[i];
        }
        return XM_OK;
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
            /* 失败点：工作区里已有半成品，但**调用方的 `y` 一个元素都没写**
             * ⇒ 调用方保持调用方原值（22 篇 §3.1）。 */
            return XM_NUMERIC;
        }
        s->scratch[i] = v;
    }
    /* ── 提交点：此处之后没有任何可失败的调用 ⇒ 一次性写入调用方出参 ── */
    for (int64_t i = 0; i < s->n; ++i) {
        y[i] = s->scratch[i];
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
    if (s->kind == kKindDop853) {
        /* 连续延拓的项数：CONPAR 4 项 + 外层 4 项 + 1 次乘加 ⇒ 约 24 次运算 */
        if ((s->c5 == nullptr) || (s->c6 == nullptr) || (s->c7 == nullptr) || (s->c8 == nullptr)) {
            return XM_BAD_PARAM;
        }
        const double s1 = 1.0 - s01;
        double mag = 0.0;
        for (int64_t i = 0; i < s->n; ++i) {
            const double conpar =
                s->c5[i] + (s01 * (s->c6[i] + (s1 * (s->c7[i] + (s01 * s->c8[i])))));
            mag += std::fabs(s->y0[i]) + (s01 * std::fabs(s->f0[i])) +
                   (s1 * std::fabs(s->y1[i])) + (s01 * std::fabs(s->f1[i])) +
                   (s1 * std::fabs(conpar)) + std::fabs(s->c5[i]) + (s01 * std::fabs(s->c6[i])) +
                   (s1 * std::fabs(s->c7[i])) + (s01 * std::fabs(s->c8[i]));
        }
        *bound = GammaK(24.0) * mag;
        return XM_OK;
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
    *bound = GammaK(8.0) * mag;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
