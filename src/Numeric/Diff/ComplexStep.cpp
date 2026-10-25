/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ComplexStep.cpp
 *  模块:   numeric（L6 数值方法） / diff（复步长求导）
 *  职责:   复步长微分：单次求值取虚部，截断与舍入的分离
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 复步长的精度来自「虚部没有相消」**：对解析函数 f，
 *      `Im f(x + i·h) = h·f'(x) + O(h²)` ⇒ 虚部**直接**含一阶导数，不与
 *      任何其它量相减 ⇒ 没有差分的相消误差，精度可达机器精度（而实数差分
 *      的舍入误差是 `ε·|f|/h`）。代价是被微函数必须**解析**（绝对值、比较、
 *      分支一律失效）⇒ 调用方未声明解析性时本路径**拒绝**（盒式头 R1）。
 *
 *      **R2 截断误差分两件事说**：渐近领头项是 **h²·f'''/6**（不是 f''）⇒ 给了
 *      `fdddBound`（|f'''| 界）就能给出它的量级（**估计**）；而**严格**上界要用
 *      Cauchy 余项形式 `f(x+ih) = f(x) + ih·f'(x) − h²·f''(ξ)/2` ⇒ 需要
 *      `fddBound`（|f''| 界），此时误差 ≤ `h·|f''|/2` ⇒ `cert` 才可升为
 *      BOUNDED。两者缺一不可，给不出对应界时截断只给**估计**。
 *
 *      **R3 截断估计用两个步长做**：h 与 2h 的结果之差 ≈ 3·(h²·f'''/6)
 *      ⇒ 差的三分之一即 h 步长的截断误差**估计**。
 *
 *      **R4 失败路径不写调用方出参（22 篇 §3.1；P2 型整改）**：逐点取虚部在循环里
 *      推进，一旦某点的导数非有限就返回 `XM_NUMERIC` ⇒ 若在循环里就写调用方的
 *      `deriv`，失败时调用方读到的是**半成品**（前若干点是新值、其余是旧值）⇒
 *      调用方分不清「读到半成品」与「读到旧值」⇒ 故循环里写**层内工作区**，
 *      **全部算完、确认不会再失败后一次性提交**到 `deriv`。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/differentiate、numeric/internal/XmI_Numeric.h
 *  导出:   xm::numeric::ComplexStepDeriv
 *  不变量: 成功时 deriv 逐点有限；errAbs >= 0；errEst >= 0
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O605：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：加求导点数上界判红（四块
 *                      n 元工作区 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上，25 篇 §3）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞
 *                      （① **不承诺**字面返回 XM_OOM）
 *      2026-10-25  rev4  W-N6a（22 篇 §3.1 P2 型整改）：导数值先写层内工作区、
 *                      全部算完才一次性提交到调用方的 `deriv` ⇒ 失败（XM_NUMERIC）
 *                      时 `deriv` 保持调用方原值（不再留半成品）
 *============================================================================*/

#include "XMath/Numeric/Differentiate.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"


namespace xm {
namespace numeric {

namespace {

/// 复步长的默认步长（1e-20：虚部量级远在次正规区之上，且 h² 项可忽略）
constexpr double kDefaultStep = 1.0e-20;

} /* namespace */

XmStatus ComplexStepDeriv(const XmDiffOptions* opt, XmNumericEvalC fc, void* ud, const double* x,
                           int64_t n, double* deriv, double* errAbs, double* errEst, XmCert* cert)
{
    if ((opt == nullptr) || (fc == nullptr) || (x == nullptr) || (deriv == nullptr) ||
        (errAbs == nullptr) || (errEst == nullptr) || (cert == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    /* 解析性未声明 ⇒ 复步长的前提不成立（盒式头 R1） */
    if (opt->analytic == 0) {
        return XM_UNSUPPORTED;
    }
    /* D-45 ①「有界分配」：四块 n 元工作区（虚部 / 实部 × 两遍）⇒ 上界先判红
     * ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。 */
    if (n > XM_NUMERIC_MAX_WORK_ELEMS) {
        return XM_BAD_PARAM;
    }
    const double h = (opt->h > 0.0) ? opt->h : kDefaultStep;
    const double h2 = 2.0 * h;

    std::vector<double> xi(static_cast<size_t>(n), 0.0);
    std::vector<double> fr(static_cast<size_t>(n), 0.0);
    std::vector<double> fi(static_cast<size_t>(n), 0.0);
    std::vector<double> fi2(static_cast<size_t>(n), 0.0);

    /* 第一遍：步长 h */
    for (int64_t i = 0; i < n; ++i) {
        xi[static_cast<size_t>(i)] = h;
    }
    XmStatus st = fc(x, xi.data(), n, fr.data(), fi.data(), ud);
    if (st != XM_OK) {
        return st;
    }
    /* 第二遍：步长 2h（只用于截断估计） */
    for (int64_t i = 0; i < n; ++i) {
        xi[static_cast<size_t>(i)] = h2;
    }
    st = fc(x, xi.data(), n, fr.data(), fi2.data(), ud);
    if (st != XM_OK) {
        return st;
    }

    double absSum = 0.0;
    double estSum = 0.0;
    /* 22 篇 §3.1（盒式头 R4）：**循环内不写调用方缓冲** —— 先写层内工作区，
     * 全部算完、确认不会再失败后才一次性提交（P2 型：中途失败 ⇒ 半成品）。 */
    std::vector<double> derivOut(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        const double d = fi[static_cast<size_t>(i)] / h;
        const double d2 = fi2[static_cast<size_t>(i)] / h2;
        if (!Xm_IsFinite(d) || !Xm_IsFinite(d2)) {
            /* 失败点：此时 `deriv` 一个元素都没写 ⇒ 调用方的 `deriv` 保持调用方
             * 原值（22 篇 §3.1；D-105 ④：XM_NUMERIC 下写出 NaN/Inf **不豁免**）。 */
            return XM_NUMERIC;
        }
        derivOut[static_cast<size_t>(i)] = d;
        /* 舍入：虚部的相对舍入传递到导数（γ₈ 量级） */
        absSum += GammaK(8) * std::fabs(d);
        /* 截断估计：给了 |f'''| 界 ⇒ 用渐近领头项 h²·|f'''|/6；
         * 否则用两个步长之差 / 3（h²·f'''/6 的经验估计） */
        if (opt->fdddBound > 0.0) {
            estSum += (h * h * opt->fdddBound) / 6.0;
        } else {
            estSum += std::fabs(d - d2) / 3.0;
        }
    }
    /* 截断的**严格**上界：给了 |f''| 界时用 Cauchy 余项形式
     * （f(x+ih) = f(x) + ih·f'(x) − h²·f''(ξ)/2 ⇒ |误差| ≤ h·|f''|/2） */
    if (opt->fddBound > 0.0) {
        const double trunc = (h * opt->fddBound) / 2.0;
        for (int64_t i = 0; i < n; ++i) {
            absSum += trunc;
        }
        *cert = XM_CERT_BOUNDED;
    } else {
        *cert = XM_CERT_UNVERIFIED;
    }
    /* ── 提交点：此处之后没有任何可失败的调用 ⇒ 一次性写入调用方出参 ── */
    for (int64_t i = 0; i < n; ++i) {
        deriv[i] = derivOut[static_cast<size_t>(i)];
    }
    *errAbs = absSum;
    *errEst = estSum;
    return XM_OK;
}

} /* namespace numeric */
} /* namespace xm */
