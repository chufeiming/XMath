/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Solve.cpp
 *  模块:   numeric（L6 数值方法） / ode（求解器对外入口）
 *  职责:   显式 RK45 初值积分：步长控制、事件检测、稠密输出与结果组装
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 结果原子提交**：全部中间量算在局部缓冲里，**完全结束后**一次写入
 *      `result`；中途任何失败都**不写** `result` 的任何字段（22 篇 §3.1）⇒
 *      调用方可安全复用上一次的缓冲。失败时释放本次分配的稠密输出状态（否则
 *      泄漏），并把停止原因写进**独立诊断出参**。
 *
 *      **R2 只保留「最后一步」的稠密输出**：调用方要的是终点附近的取值 ⇒ 每步
 *      都留一份稠密输出要多占 4n 个双精度数且无人使用；头注释写明「求值时刻
 *      须落在最后一步内」。
 *
 *      **R3 误差界只承诺「可算的 E1 部分」**：本实现累加各步的局部舍入上界，
 *      **不含**误差沿解的传播放大（那需要 Lipschitz 信息，调用方给不出）⇒
 *      `err` 不是严格的全局误差界，`cert` 恒为 UNVERIFIED；全局截断误差走
 *      `errEstimateAbs`（**估计**）。
 *
 *      **R4 事件只认符号变化**：切向零点不被检出（10 篇 §4.6 的明确限制）。
 *
 *      **R5 接受步与拒步走两条不同的缩放路径**：接受步用 PI 因子（StepControl.cpp
 *      的 `StepControlFactor`：safety · err^(−0.16) · errPrev^(−0.04)）；拒步用
 *      **满阶**因子（`StepControlRejectFactor`：safety · err^(−1/5)）。理由：误差
 *      估计 O(h⁵) ⇒ 拒步要一次把估计拉回 1 以下必须用满阶指数 1/5；沿用接受步
 *      拆分后的 0.16 只消掉 80% 的超出量（err ↦ err^0.2）⇒ 连续拒步，且在 PI 形
 *      下拒步循环永不终止。两条路径的分工由 StepControl.cpp 的盒式头 R3 承担。
 *
 *      **R6 格式分派在「入参校验之后、结果提交之前」**：本文件只做**共用**的
 *      校验（空指针 / structSize / 容差 / 分量数上界 / 容量）与分派 ⇒ RK45 与
 *      DOP853 两条路径的失败语义一致（22 篇 §3.1：除 XM_OVERFLOW 写需求数外，
 *      其余失败一律不写出参）。DOP853 的实现整体在 `Dop853.cpp`（含它自己的
 *      求解循环）⇒ 本文件的 RK45 循环**一字未改** ⇒ 既有行为逐位不变。
 *
 *      **R7 分派仍是「一层分派、三份实现」**：ARK/IMEX 的求解循环整体在
 *      `ArkImex.cpp`（与 R6 的 DOP853 同构）⇒ 本文件的 RK45 循环**一字未改**
 *      ⇒ 既有行为逐位不变；三条路径的失败语义一致（除 XM_OVERFLOW 写需求数外，
 *      其余失败一律不写出参）。
 *
 *      **R8 任何「调用方可控的 n」判红都必须排在读调用方缓冲之前**：本入口在
 *      校验阶段会读调用方的初值缓冲（`opt->y0[0..n)`，查 NaN）⇒ 若 n 超出该
 *      路径的上界，**先判红、再扫描**才有意义（否则一次虚报的 n 就会把调用方
 *      的缓冲越界读一遍）。三条路径各有自己的上界：共用的 **7n** 上界
 *      （`XM_NUMERIC_MAX_WORK_ELEMS / 7`）与 ARK/IMEX 专属的 **n** 上界
 *      （`XM_NUMERIC_MAX_NODES`）⇒ **两处判红都必须在扫描之前**。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/ode、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_SolveOde、XmNumeric_OdeDense、XmNumeric_OdeResultFree
 *  不变量: 成功时 result->steps > 0 且 result->rhsEvals >= 7·result->steps；
 *          result->cert 恒为 XM_CERT_UNVERIFIED；失败时 result 不被改写
 *  线程:   confined（一次求解内的状态在本文件局部；不同求解互不共享）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O604：L6 数值方法层首批落地）
 *      2026-10-21  rev2  拒步路径改用满阶指数（`StepControlRejectFactor`）：
 *                      B-11 的 rk45 RHS/步 20.71 ⇒ 7.15（拒步 182 ⇒ 2）
 *      2026-10-23  rev3  W18（D-45 ①「有界分配」）：加分量数上界判红（受约束的
 *                      是 7n 个阶段导数槽 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在**有界的小额申请**上）
 *      2026-10-23  rev4  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_WORK_ELEMS（唯一公共定义点 numeric/chebyshev）
 *                      ⇒ 只留一份数字；并按裁定二订正「分配失败不可达」措辞；**另**
 *                      把分量数上界判红**前移到 NaN 扫描之前**（避免虚报 n 时越界读）
 *      2026-10-24  rev5  W-K1：格式分派扩展为 **RK45 + DOP853**（LSODA / ARK-IMEX
 *                      仍诚实返回 XM_UNSUPPORTED）；DOP853 的实现与求解循环在
 *                      `Dop853.cpp`；本文件的 RK45 循环未改
 *      2026-11-15  rev6  W-R12-ARK：格式分派扩展为 **RK45 + DOP853 + ARK/IMEX**
 *                      （LSODA 仍诚实返回 XM_UNSUPPORTED）；ARK/IMEX 的实现与求解
 *                      循环在 `ArkImex.cpp`；**刚性声明 stiffHint = 1 仅 ARK/IMEX
 *                      路径接受**（另两条显式非刚性路径照旧拒绝）；ARK/IMEX 另有
 *                      n ≤ XM_NUMERIC_MAX_NODES 的判红（O(n²) 工作区）；
 *                      **RK45 与 DOP853 两条循环一字未改** ⇒ 既有行为逐位不变
 *      2026-11-15  rev7  R12 收口期：ARK/IMEX 的 **n ≤ XM_NUMERIC_MAX_NODES
 *                      判红前移到 O(n) 的 NaN 扫描之前**（rev4 的同一条不变量
 *                      在 ARK 路径上被 rev6 破掉）⇒ 修 ASan 抓出的**越界读**
 *                      （`stack-buffer-overflow` @ NaN 扫描处；见 26 篇 A-240）；
 *                      **可观察行为零变化**（与扫描同一个 `XM_BAD_PARAM`）
 *============================================================================*/

#include "XMath/Numeric/Ode.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>
#include "../Internal/XmI_Numeric.h"
#include "XmI_OdeArkImex.h"
#include "XmI_OdeDop853.h"


namespace {

using xm::numeric::GammaK;
using xm::numeric::kUnitRoundoff;
using xm::numeric::LocateEvent;
using xm::numeric::OdeDenseCreate;
using xm::numeric::OdeDenseDestroy;
using xm::numeric::OdeDenseErrBound;
using xm::numeric::OdeDenseEval;
using xm::numeric::OdeDenseSet;
using xm::numeric::Rk45Step;
using xm::numeric::StepControlFactor;
using xm::numeric::StepControlRejectFactor;

/// 初始步长启发式的下限阈值（Hairer 口径：误差范数过小时用绝对步长起步）
constexpr double kTinyNorm = 1.0e-5;

/// 初始步长系数（Hairer 口径：h₀ = 0.01·d₀/d₁）
constexpr double kInitStepFactor = 0.01;

/// 终点判定的舍入容差（4 个 ulp 量级：一步之后 t 落到终点的浮点邻域内即算到达）
constexpr double kEndTolFactor = 4.0;

} /* namespace */

XmStatus XmNumeric_SolveOde(const XmOdeOptions* opt, XmOdeResult* result, XmOdeStopReason* reason)
{
    /* ── 入参校验（03 篇 §5.1：NaN 入参判坏参数） ── */
    if ((opt == nullptr) || (result == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (opt->structSize != static_cast<uint32_t>(sizeof(XmOdeOptions))) {
        return XM_BAD_PARAM;
    }
    if (result->structSize != static_cast<uint32_t>(sizeof(XmOdeResult))) {
        return XM_BAD_PARAM;
    }
    if ((opt->rhs == nullptr) || (opt->y0 == nullptr) || (opt->n < 1)) {
        return XM_BAD_PARAM;
    }
    if (!(opt->rtol > 0.0) || !(opt->atol > 0.0) || !(opt->minStep > 0.0)) {
        return XM_BAD_PARAM;
    }
    if (opt->maxSteps < 1) {
        return XM_BAD_PARAM;
    }
    if (Xm_IsNaN(opt->t0) || Xm_IsNaN(opt->tEnd)) {
        return XM_BAD_PARAM;
    }
    if (opt->t0 == opt->tEnd) {
        return XM_BAD_PARAM;
    }
    const int64_t n = opt->n;
    /* D-45 ①「有界分配」：本入口的层内工作区是 **7n** 个阶段导数槽（加 6 块
     * n 元缓冲）⇒ 上界先判红 ⇒ 分配量有可证上界 ⇒ 分配失败被限制在有界的
     * 小额申请上（25 篇 §3：分配失败必须被处理，XM_OOM 是正常返回码；⚠ 裁定二：
     * ① **不承诺**字面返回 XM_OOM）。
     * 判据取「元素数 7n ≤ XM_NUMERIC_MAX_WORK_ELEMS」而不是「n ≤ 该上限」：
     * 受约束的是 7n。
     * ⚠ 写成除法形式（而不是 `7 * n`）以免 `7 * n` 在超大 n 上整数溢出（22 篇 §4：
     * 禁 int 参与尺寸计算）。
     * ⚠ **必须排在下面那次 O(n) 的 NaN 扫描之前**：否则一个虚报的 n 会先把调用方
     *   的初值缓冲扫一遍（越界读的风险 + 无谓的时间开销）。 */
    if (n > (XM_NUMERIC_MAX_WORK_ELEMS / 7)) {
        return XM_BAD_PARAM;
    }
    /* ARK/IMEX 路径的层内工作区是 **O(n²)**（矩阵 (I − hγJ) 就地 LU）⇒ 另有
     * n ≤ XM_NUMERIC_MAX_NODES 的判红（28 篇 D-45 ①「有界分配」：上界先判红 ⇒
     * 分配量有可证上界 ⇒ 分配失败被限制在有界的小额申请上）。
     * ⚠ **必须排在下面那次 O(n) 的 NaN 扫描之前**：ARK/IMEX 的上界
     *   （1024）比共用的 7n 上界（149 796）**严格更小** ⇒ 若本判红排在扫描之后，
     *   一个虚报的 n（n = 上界 + 1）会先把调用方的初值缓冲扫一遍 ⇒ **越界读**
     *   （ASan 实测抓到 `stack-buffer-overflow`，R12 收口期；见 26 篇 A-240）。
     * ⚠ **可观察行为零变化**：本判红与 NaN 扫描**返回同一个 `XM_BAD_PARAM`** ⇒
     *   错误码、写出参口径（22 篇 §3.1）逐项不变；且判据只看 `method`（ARK/IMEX
     *   专属）⇒ 非 ARK 路径的判红顺序与错误码**逐项不变**。 */
    if ((opt->method == static_cast<uint8_t>(XM_ODE_ARK_IMEX)) &&
        (n > XM_NUMERIC_MAX_NODES)) {
        return XM_BAD_PARAM;
    }
    for (int64_t i = 0; i < n; ++i) {
        if (Xm_IsNaN(opt->y0[i])) {
            return XM_BAD_PARAM;
        }
    }
    /* 格式与刚性声明：明确拒绝，不静默换后端。
     * ⚠ **LSODA 仍未实现** ⇒ 继续诚实返回 XM_UNSUPPORTED（本版实现 RK45、
     *   DOP853 两条显式非刚性路径 + ARK/IMEX 一条线性隐式型基对路径）。 */
    if ((opt->method != static_cast<uint8_t>(XM_ODE_RK45)) &&
        (opt->method != static_cast<uint8_t>(XM_ODE_DOP853)) &&
        (opt->method != static_cast<uint8_t>(XM_ODE_ARK_IMEX))) {
        return XM_UNSUPPORTED;
    }
    /* 刚性声明：**只有 ARK/IMEX 路径接受** stiffHint = 1（该路径恒为隐式线性化
     * ⇒ 刚性声明不改变算法，只作调用方的意图登记）；RK45 / DOP853 两条显式
     * 非刚性路径**照旧**拒绝（22 篇 §3.1：校验阶段失败 ⇒ 不写 reason）。 */
    if ((opt->stiffHint != 0) &&
        (opt->method != static_cast<uint8_t>(XM_ODE_ARK_IMEX))) {
        return XM_UNSUPPORTED;
    }
    if ((result->y == nullptr) || (result->yCap < n)) {
        result->n = n;  /* XM_OVERFLOW：写需求数，调用方扩容后重试 */
        return XM_OVERFLOW;
    }

    /* DOP853 路径（12 级显式 RK 8(5,3) + 7 阶稠密输出；见 Dop853.cpp）。
     * ⚠ 入参校验与结果提交口径与本文件的 RK45 路径**共用**：校验在上、提交在下。 */
    if (opt->method == static_cast<uint8_t>(XM_ODE_DOP853)) {
        return xm::numeric::SolveOdeDop853(opt, result, reason);
    }

    /* ARK/IMEX 路径（线性隐式型基对；见 ArkImex.cpp）。
     * ⚠ 失败语义与另两条路径**一致**：除 XM_OVERFLOW 写需求数外，其余失败一律
     *   不写出参（22 篇 §3.1）⇒ 停止原因只走独立诊断出参 reason。 */
    if (opt->method == static_cast<uint8_t>(XM_ODE_ARK_IMEX)) {
        return xm::numeric::SolveOdeArkImex(opt, result, reason);
    }

    const double dir = (opt->tEnd > opt->t0) ? 1.0 : -1.0;
    const double span = opt->tEnd - opt->t0;
    /* 事件回调上下文：绑一次（事件分支里反复传同一个指针） */
    void* const eventData = opt->eventData;

    std::vector<double> y(static_cast<size_t>(n), 0.0);
    std::vector<double> y5(static_cast<size_t>(n), 0.0);
    std::vector<double> errv(static_cast<size_t>(n), 0.0);
    std::vector<double> k(static_cast<size_t>(7 * n), 0.0);
    std::vector<double> f0(static_cast<size_t>(n), 0.0);
    std::vector<double> f1(static_cast<size_t>(n), 0.0);
    std::vector<double> tmp(static_cast<size_t>(n), 0.0);
    for (int64_t i = 0; i < n; ++i) {
        y[static_cast<size_t>(i)] = opt->y0[i];
    }

    void* dense = nullptr;
    XmStatus status = OdeDenseCreate(n, &dense);
    if (status != XM_OK) {
        if (reason != nullptr) {
            *reason = XM_ODE_SOLVER_FAIL;
        }
        return status;
    }

    /* ── 初始步长（Hairer 启发式） ── */
    status = opt->rhs(opt->t0, y.data(), f0.data(), opt->rhsData);
    int64_t rhsEvals = 1;
    if (status != XM_OK) {
        OdeDenseDestroy(dense);
        if (reason != nullptr) {
            *reason = XM_ODE_SOLVER_FAIL;
        }
        return status;
    }
    for (int64_t i = 0; i < n; ++i) {
        if (!Xm_IsFinite(f0[static_cast<size_t>(i)])) {
            OdeDenseDestroy(dense);
            if (reason != nullptr) {
                *reason = XM_ODE_NONFINITE;
            }
            return XM_NUMERIC;
        }
    }
    double d0 = 0.0;
    double d1 = 0.0;
    for (int64_t i = 0; i < n; ++i) {
        const double sc = opt->atol + (opt->rtol * std::fabs(y[static_cast<size_t>(i)]));
        const double e0 = std::fabs(y[static_cast<size_t>(i)]) / sc;
        const double e1 = std::fabs(f0[static_cast<size_t>(i)]) / sc;
        if (e0 > d0) {
            d0 = e0;
        }
        if (e1 > d1) {
            d1 = e1;
        }
    }
    double h0;
    if ((d0 < kTinyNorm) || (d1 < kTinyNorm)) {
        h0 = 1.0e-6;
    } else {
        h0 = kInitStepFactor * d0 / d1;
    }
    if (h0 > span) {
        h0 = span;
    }
    double h = dir * h0;

    double t = opt->t0;
    int64_t steps = 0;
    int64_t rejected = 0;
    double errPrev = 0.0;      /* 上一步的归一化误差（<= 0 表示无历史） */
    double errAccum = 0.0;     /* 局部 E1 舍入的累加 */
    double truncAccum = 0.0;   /* 局部截断误差估计的累加 */
    double eventTime = std::numeric_limits<double>::quiet_NaN();
    bool eventFound = false;
    XmOdeStopReason stopReason = XM_ODE_END_TIME;
    status = XM_OK;

    while (true) {
        if ((steps + rejected) >= opt->maxSteps) {
            stopReason = XM_ODE_MAX_STEPS;
            status = XM_CONVERGENCE;
            break;
        }
        double hAbs = std::fabs(h);
        const double remain = std::fabs(opt->tEnd - t);
        bool clipped = false;
        if (hAbs > remain) {
            /* 末步：精确取剩余距离（避免越过终点） */
            h = opt->tEnd - t;
            hAbs = remain;
            clipped = true;
        }
        if (!clipped && (hAbs < opt->minStep)) {
            stopReason = XM_ODE_MIN_STEP;
            status = XM_CONVERGENCE;
            break;
        }

        status = Rk45Step(t, y.data(), h, opt->rhs, opt->rhsData, n, y5.data(), k.data(),
                          errv.data());
        rhsEvals += 7;
        if (status != XM_OK) {
            stopReason = (status == XM_NUMERIC) ? XM_ODE_NONFINITE : XM_ODE_SOLVER_FAIL;
            break;
        }

        /* 归一化误差范数：|Δy| / (atol + rtol·|y|) 的无穷范数 */
        double errNorm = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            const double sc =
                opt->atol + (opt->rtol * std::fmax(std::fabs(y[static_cast<size_t>(i)]),
                                                    std::fabs(y5[static_cast<size_t>(i)])));
            const double e = std::fabs(errv[static_cast<size_t>(i)]) / sc;
            if (e > errNorm) {
                errNorm = e;
            }
        }
        if (!Xm_IsFinite(errNorm)) {
            stopReason = XM_ODE_NONFINITE;
            status = XM_NUMERIC;
            break;
        }

        if (errNorm > 1.0) {
            /* 拒步：按**满阶**指数 1/5 缩短步长（一次拒步即把估计拉回 1 以下；
             * 沿用接受步路径拆分后的 0.16 会只消掉 80% 的超出量 ⇒ 连续拒步） */
            double factor = 0.0;
            StepControlRejectFactor(errNorm, &factor);
            h = h * factor;
            ++rejected;
            continue;
        }

        /* 接受本步：先写稠密输出（事件定位与事后插值都要用它） */
        for (int64_t i = 0; i < n; ++i) {
            f1[static_cast<size_t>(i)] = k[static_cast<size_t>((6 * n) + i)];
        }
        OdeDenseSet(dense, t, h, y.data(), f0.data(), y5.data(), f1.data());

        /* 事件检测（只认符号变化，盒式头 R4） */
        if (opt->event != nullptr) {
            double gStart = 0.0;
            double gEnd = 0.0;
            status = opt->event(t, y.data(), n, &gStart, eventData);
            if (status != XM_OK) {
                stopReason = XM_ODE_SOLVER_FAIL;
                break;
            }
            status = opt->event(t + h, y5.data(), n, &gEnd, eventData);
            if (status != XM_OK) {
                stopReason = XM_ODE_SOLVER_FAIL;
                break;
            }
            if (gStart == 0.0) {
                eventTime = t;
                eventFound = true;
            } else if (gEnd == 0.0) {
                eventTime = t + h;
                eventFound = true;
            } else if ((gStart > 0.0) != (gEnd > 0.0)) {
                status = LocateEvent(dense, opt->event, eventData, n, &eventTime);
                if (status != XM_OK) {
                    stopReason = XM_ODE_SOLVER_FAIL;
                    break;
                }
                eventFound = true;
            }
            if (eventFound) {
                /* 事件时刻的解 = 稠密输出在该时刻的取值 */
                status = OdeDenseEval(dense, eventTime, tmp.data());
                if (status != XM_OK) {
                    stopReason = XM_ODE_SOLVER_FAIL;
                    break;
                }
                for (int64_t i = 0; i < n; ++i) {
                    y[static_cast<size_t>(i)] = tmp[static_cast<size_t>(i)];
                }
                t = eventTime;
                ++steps;
                stopReason = XM_ODE_EVENT;
                status = XM_OK;
                break;
            }
        }

        /* 局部 E1 舍入上界：|y| + |增量| 的量级（增量 = h·Σbᵢkᵢ） */
        double local = 0.0;
        for (int64_t i = 0; i < n; ++i) {
            local += std::fabs(y[static_cast<size_t>(i)]) +
                     std::fabs(y5[static_cast<size_t>(i)] - y[static_cast<size_t>(i)]);
        }
        errAccum += GammaK(16) * local;
        for (int64_t i = 0; i < n; ++i) {
            truncAccum += std::fabs(errv[static_cast<size_t>(i)]);
        }

        t += h;
        for (int64_t i = 0; i < n; ++i) {
            y[static_cast<size_t>(i)] = y5[static_cast<size_t>(i)];
            f0[static_cast<size_t>(i)] = f1[static_cast<size_t>(i)];
        }
        ++steps;

        double factor = 0.0;
        StepControlFactor(errNorm, errPrev, &factor);
        errPrev = errNorm;
        h = h * factor;

        /* 终点判定：落在终点的浮点邻域内即算到达 */
        const double endTol = kEndTolFactor * kUnitRoundoff *
                              std::fmax(1.0, std::fabs(opt->tEnd));
        if (std::fabs(opt->tEnd - t) <= endTol) {
            t = opt->tEnd;
            stopReason = XM_ODE_END_TIME;
            status = XM_OK;
            break;
        }
    }

    if (status != XM_OK) {
        OdeDenseDestroy(dense);
        if (reason != nullptr) {
            *reason = stopReason;
        }
        return status;
    }

    for (int64_t i = 0; i < n; ++i) {
        result->y[i] = y[static_cast<size_t>(i)];
    }
    XmOdeResult out = {};
    out.structSize = static_cast<uint32_t>(sizeof(XmOdeResult));
    out.y = result->y;
    out.yCap = result->yCap;
    out.n = n;
    out.err.abs = errAccum;
    out.err.rel = 0.0;
    out.errEstimateAbs = truncAccum;
    out.tEnd = t;
    out.eventTime = eventTime;
    out.steps = steps;
    out.rejected = rejected;
    out.rhsEvals = rhsEvals;
    out.reason = stopReason;
    out.cert = XM_CERT_UNVERIFIED;  /* 全局误差不可认证（盒式头 R3） */
    out.dense = dense;
    for (int32_t i = 0; i < 4; ++i) {
        out.reserved[i] = 0;
    }
    *result = out;
    if (reason != nullptr) {
        *reason = stopReason;
    }
    return XM_OK;
}

XmStatus XmNumeric_OdeDense(const XmOdeResult* r, double t, double* y, XmErrBound* err)
{
    if ((r == nullptr) || (y == nullptr) || (err == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (r->n < 1) {
        return XM_BAD_PARAM;
    }
    if (r->dense == nullptr) {
        return XM_INVALID_STATE;
    }
    if (Xm_IsNaN(t)) {
        return XM_BAD_PARAM;
    }
    const XmStatus st = OdeDenseEval(r->dense, t, y);
    if (st != XM_OK) {
        return st;
    }
    double bound = 0.0;
    const XmStatus st2 = OdeDenseErrBound(r->dense, t, &bound);
    if (st2 != XM_OK) {
        return st2;
    }
    err->abs = bound;
    err->rel = 0.0;
    return XM_OK;
}

void XmNumeric_OdeResultFree(XmOdeResult* result)
{
    if (result == nullptr) {
        return;
    }
    if (result->dense != nullptr) {
        OdeDenseDestroy(result->dense);
        result->dense = nullptr;
    }
}
