/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestNumericChebyshev.cpp
 *  模块:   tests/Unit/Numeric（L6 数值方法层） / chebyshev
 *  职责:   Chebyshev 节点生成器与 Clenshaw 求值的性质 / 参照 / 负路径断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **参照路径必须与被测路径不同**：被测实现走「Jacobi 矩阵 + QL 隐式移位」
 *      （纯四则与开方，不调三角函数），本套件的参照值用 libm 的 `cos` 逐点算
 *      ⇒ 两者算法路径独立 ⇒ 节点错了不会被同一处错误"对消"掉。
 *
 *      **权矩条件是节点与权的联合性质断言**：Gauss–Chebyshev 权满足
 *      `Σ w_i·T_j(x_i) = π`（j 偶）/ `0`（j 奇）⇒ 这条断言同时盯住节点与权，
 *      比单看 Σw 更强。
 *
 *      **负路径与正路径同权重**：空指针、n 越界、失败不写出参，逐条断言。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Numeric/Chebyshev.h
 *  导出:   XmTest_NumericChebyshev_Run
 *  不变量: 失败路径不写 err / value
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O607：L6 数值方法层单元测试）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Numeric/Chebyshev.h"

#include <cmath>
#include <cstdint>
#include <vector>

namespace {

/// 哨兵值：验证「失败路径不写出参」（22 篇 §3.1）
constexpr double kSentinel = -98765.4321;

/// T_j(x)：测试侧的独立参照（libm 的 cos，与被测的 QL 路径不同）
double ChebRef(int32_t j, double x)
{
    return std::cos(j * std::acos(x));
}

/// Gauss 型节点：参照值 cos((2k−1)π/(2n))，k = 1…n
void RunGaussNodes(xmt::Case& c)
{
    const int32_t n = 8;
    std::vector<double> x(static_cast<size_t>(n), 0.0);
    std::vector<double> w(static_cast<size_t>(n), 0.0);
    XmErrBound err{0.0, 0.0};
    c.Status(XmNumeric_ChebyshevNodesGauss(n, x.data(), w.data(), &err), XM_OK,
             "Gauss 节点生成成功");
    c.Check(err.abs >= 0.0 && Xm_IsFinite(err.abs), "err 是有限非负值");
    c.Check(err.rel >= 0.0, "err.rel 非负");

    /* 节点参照：与 cos((2k−1)π/(2n)) 比较（库按**升序**返回 ⇒ 参照取负号） */
    const double pi = 3.14159265358979323846;
    for (int32_t k = 0; k < n; ++k) {
        const double ref =
            -std::cos((((2.0 * static_cast<double>(k + 1)) - 1.0) * pi) / (2.0 * n));
        c.NearT("Gauss 节点", static_cast<double>(k), x[static_cast<size_t>(k)], ref, 1.0e-15,
                "参照值由 libm cos 独立给出（升序）；QL 特征值的舍入量级 ~n·u");
    }
    /* 节点严格落在 (−1,1) 内且严格递增 */
    bool increasing = true;
    for (int32_t k = 0; k < n; ++k) {
        if (!((x[static_cast<size_t>(k)] > -1.0) && (x[static_cast<size_t>(k)] < 1.0))) {
            increasing = false;
        }
        if ((k > 0) && !(x[static_cast<size_t>(k)] > x[static_cast<size_t>(k - 1)])) {
            increasing = false;
        }
    }
    c.Check(increasing, "Gauss 节点严格递增且落在 (−1,1) 内");

    /* 权：全正、Σw = π */
    bool positive = true;
    double sum = 0.0;
    for (int32_t k = 0; k < n; ++k) {
        if (!(w[static_cast<size_t>(k)] > 0.0)) {
            positive = false;
        }
        sum += w[static_cast<size_t>(k)];
    }
    c.Check(positive, "Gauss 权全为正");
    c.Near("Gauss 权之和 = π", sum, pi, 1.0e-15, "权为等权 π/n 的谱求积权；n=8 时求和舍入 ~n·u");

    /* 权矩条件：∫_{-1}^{1} T_j(x)/√(1−x²) dx = π（j=0）/ 0（j ≥ 1）
     * ⇒ 离散求积给出 Σ w_i·T_j(x_i) = π（j=0）/ 0（j ≥ 1） */
    for (int32_t j = 0; j < 6; ++j) {
        double moment = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            moment += w[static_cast<size_t>(k)] * ChebRef(j, x[static_cast<size_t>(k)]);
        }
        if (j == 0) {
            c.Near("零次权矩 = π", moment, pi, 1.0e-13, "权矩求和的舍入 ~n·u·|w|·|T|");
        } else {
            c.Near("j≥1 的权矩 = 0", moment, 0.0, 1.0e-13,
                   "Chebyshev 权下的 T_j 与常数正交（j ≥ 1）；权矩求和的舍入 ~n·u·|w|·|T|");
        }
    }
}

/// Lobatto 节点：端点 ±1、内部点为 U_{n−2} 的零点
void RunLobattoNodes(xmt::Case& c)
{
    XmErrBound err{0.0, 0.0};
    double x4[4] = {0.0, 0.0, 0.0, 0.0};
    c.Status(XmNumeric_ChebyshevNodesLobatto(4, x4, &err), XM_OK, "Lobatto 节点生成成功");
    c.Near("Lobatto n=4 首节点", x4[0], -1.0, 0.0, "定义：首节点恒为 −1（精确赋值）");
    c.Near("Lobatto n=4 末节点", x4[3], 1.0, 0.0, "定义：末节点恒为 1（精确赋值）");
    c.Near("Lobatto n=4 内部点 1", x4[1], -0.5, 1.0e-15, "参照 cos(2π/3)；QL 特征值舍入 ~n·u");
    c.Near("Lobatto n=4 内部点 2", x4[2], 0.5, 1.0e-15, "参照 cos(π/3)；QL 特征值舍入 ~n·u");

    const int32_t n = 8;
    std::vector<double> x(static_cast<size_t>(n), 0.0);
    c.Status(XmNumeric_ChebyshevNodesLobatto(n, x.data(), &err), XM_OK, "Lobatto n=8 成功");
    const double pi = 3.14159265358979323846;
    for (int32_t k = 0; k < n; ++k) {
        /* 库按升序返回 ⇒ 参照取负号（cos(kπ/(n−1)) 是降序的） */
        const double ref = -std::cos((static_cast<double>(k) * pi) / (n - 1));
        c.NearT("Lobatto 节点", static_cast<double>(k), x[static_cast<size_t>(k)], ref, 1.0e-15,
                "参照值 cos(kπ/(n−1))（升序取负号）；QL 特征值舍入 ~n·u");
    }
}

/// Clenshaw 求值：与 Chebyshev 多项式的定义式逐点对照
void RunClenshaw(xmt::Case& c)
{
    /* c = {1, 0, 1} ⇒ T_0 + T_2 = 2x² */
    const double c3[3] = {1.0, 0.0, 1.0};
    double value = kSentinel;
    XmErrBound err{0.0, 0.0};
    c.Status(XmNumeric_ChebyshevClenshaw(3, c3, 0.5, &value, &err), XM_OK, "Clenshaw 求值成功");
    c.Near("Clenshaw T_0+T_2", value, 0.5, 1.0e-15, "T_0+T_2 = 2x²；递推舍入 ~n·u");
    c.Check(err.abs >= 0.0 && Xm_IsFinite(err.abs), "Clenshaw 的 err 是有限非负值");

    /* c = {0, 1} ⇒ T_1 = x */
    const double c1[2] = {0.0, 1.0};
    c.Status(XmNumeric_ChebyshevClenshaw(2, c1, -0.25, &value, &err), XM_OK, "Clenshaw T_1 成功");
    c.Near("Clenshaw T_1", value, -0.25, 1.0e-16, "T_1 = x；单次乘加的舍入 ~u");
}

/// 负路径：空指针、n 越界、失败不写出参
void RunNegPath(xmt::Case& c)
{
    XmErrBound err{1.0, 1.0};
    double x[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
    double w[4] = {kSentinel, kSentinel, kSentinel, kSentinel};
    const double c1[2] = {0.0, 1.0};
    double value = kSentinel;

    c.Status(XmNumeric_ChebyshevNodesGauss(0, x, w, &err), XM_BAD_PARAM, "Gauss n=0 判坏参数");
    c.Status(XmNumeric_ChebyshevNodesGauss(-1, x, w, &err), XM_BAD_PARAM, "Gauss n<0 判坏参数");
    c.Status(XmNumeric_ChebyshevNodesGauss(4, nullptr, w, &err), XM_BAD_PARAM, "Gauss 空 x 判坏参数");
    c.Status(XmNumeric_ChebyshevNodesGauss(4, x, nullptr, &err), XM_BAD_PARAM, "Gauss 空 w 判坏参数");
    c.Status(XmNumeric_ChebyshevNodesGauss(4, x, w, nullptr), XM_BAD_PARAM, "Gauss 空 err 判坏参数");
    c.Check(x[0] == kSentinel, "Gauss 失败不写 x");
    c.Check(w[0] == kSentinel, "Gauss 失败不写 w");
    c.Check(err.abs == 1.0 && err.rel == 1.0, "Gauss 失败不写 err");

    c.Status(XmNumeric_ChebyshevNodesLobatto(1, x, &err), XM_BAD_PARAM, "Lobatto n=1 判坏参数");
    c.Status(XmNumeric_ChebyshevNodesLobatto(4, nullptr, &err), XM_BAD_PARAM, "Lobatto 空 x 判坏参数");
    c.Status(XmNumeric_ChebyshevNodesLobatto(4, x, nullptr), XM_BAD_PARAM, "Lobatto 空 err 判坏参数");
    c.Check(x[0] == kSentinel, "Lobatto 失败不写 x");

    c.Status(XmNumeric_ChebyshevClenshaw(0, c1, 0.0, &value, &err), XM_BAD_PARAM, "Clenshaw n=0 判坏参数");
    c.Status(XmNumeric_ChebyshevClenshaw(2, nullptr, 0.0, &value, &err), XM_BAD_PARAM, "Clenshaw 空 c 判坏参数");
    c.Status(XmNumeric_ChebyshevClenshaw(2, c1, 0.0, nullptr, &err), XM_BAD_PARAM, "Clenshaw 空 value 判坏参数");
    c.Status(XmNumeric_ChebyshevClenshaw(2, c1, 0.0, &value, nullptr), XM_BAD_PARAM, "Clenshaw 空 err 判坏参数");
    c.Check(value == kSentinel, "Clenshaw 失败不写 value");
}

} /* namespace */

int XmTest_NumericChebyshev_Run(void)
{
    xmt::Case c;
    RunGaussNodes(c);
    RunLobattoNodes(c);
    RunClenshaw(c);
    RunNegPath(c);
    return c.Report("NumericChebyshev");
}
