/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BenchHarness.h
 *  模块:   bench（基准 harness） / harness（计时与报告基元）
 *  职责:   best-of-N 计时、防死代码消除的累加器、报告表输出、确定性输入源
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **单进程内也必须 best-of-N 取 min**：18 篇 §1.2 实测同一 Release 二进制
 *      连续多次运行、同一套件内极差可达 26%–58% ⇒ 单次采样会被调度噪声支配。
 *      本头在**一次进程内**做「窗口自适应 + 多轮取最小」；跨进程的多采样取 min
 *      由门禁 `tools/gates/benchgate.py` 负责（它按 min 读比值）。
 *
 *      **防死代码消除是本头存在的头号理由**：库函数在 LTO 下可能被整体外提或
 *      消掉（结果只写进局部变量 ⇒ 调用无副作用 ⇒ 整段消失）⇒ 基准读数变成 0 ⇒
 *      **假绿**（这是基准最常见的假绿来源，18 篇 §1.4 的"防作弊"精神同样适用
 *      于基准自身）。故本头提供 `Sink`：volatile 成员，编译器**不得**省略或
 *      合并对它的写入 ⇒ 被测调用必被保留。累加器是**函数内局部对象**，
 *      不引入任何文件作用域可变状态（01 篇 §6）。
 *
 *      **不引入第三方依赖**（ADR-3 零强制外部依赖）：计时只用 `<chrono>`，
 *      **不得**引入 Google Benchmark 之类（01 篇 §8）。
 *
 *      **时间单位行与非时间单位行分两种形态**：门禁按「回退比例」判定，而
 *      回退比例只对**耗时**有意义 ⇒ 时间读数走**数据行**（门禁可比），
 *      GFLOPS / 比例 / 次数走**注释行**（读数照常保留，但不参与比值计算；
 *      且 `--update` 生成的基线会原样带上这些注释行，信息不丢）。
 *------------------------------------------------------------------------------
 *  依赖:   仅标准库（<chrono> / <cstdint> / <cstdio> / <string> / <vector>）
 *  导出:   xmbench::Report / Sink / Rng / BenchClock / timedNs / runOnce /
 *          bestPerOpNs
 *  不变量: ① 报告表每一行形如 `B-xx | <suite> | <value> | <unit>`（4 段、竖线分隔）；
 *          ② stdout 只有报告表，诊断信息一律走 stderr（bench/Main.cpp 的契约）；
 *          ③ 无文件作用域可变状态；④ 计时用单调时钟（steady_clock）
 *  线程:   reentrant（全部为局部对象与纯函数）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（B-xx 黄金基准集的计时与报告基元）
 *============================================================================*/
#ifndef XMATH_BENCH_HARNESS_H
#define XMATH_BENCH_HARNESS_H

#include "XMath/Core/Status.h"

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace xmbench {

/// 记一次调用结果（失败时记下**首个**失败状态码 ⇒ 说明行能写出"为什么没读数"）
/// @return true ⇒ 调用成功
inline bool tally(XmStatus st, int64_t& bad, XmStatus& firstBad)
{
    if (st == XM_OK) {
        return true;
    }
    if (bad == 0) {
        firstBad = st;
    }
    ++bad;
    return false;
}

/// 失败说明行（带状态码文本；**不编造读数**，只登记事实）
inline std::string failNote(const char* id, const char* suite, const char* what, XmStatus st)
{
    return std::string(id) + " " + suite + "：" + what + "（状态码 " + XmStatus_Text(st) +
           "）⇒ 未出读数";
}

/// 单调时钟（steady_clock：不受系统时间调整影响）
using BenchClock = std::chrono::steady_clock;

/// 单轮计时的窗口下限（ns）：短于此值 ⇒ 噪声占比过高 ⇒ 放大迭代数
constexpr double kMinWindowNs = 1.0e6;
/// 迭代数上限（防止病态输入把单轮拖到不可接受）
constexpr int64_t kMaxIters = 1 << 22;
/// 输入表长度（2 的幂 ⇒ 取模用掩码，无除法开销）
constexpr size_t kTableSize = 1024;
/// **重操作**阈值（ns/次）：单次操作超过它 ⇒ 不再重复测量
/// @note 理由：像"n=512 的 QR"（实测 ~1.85 s/次）、"n=1000 的 Delaunay"
///       （实测 ~0.87 s/次）这类套件，重复 3 遍会把**整轮基准**拖到分钟级
///       （CI 要连跑 3 次采样）⇒ 重操作只留一次观测；跨进程的 best-of-N
///       仍由门禁 `tools/gates/benchgate.py` 负责（它按 min 读）。
constexpr double kExpensiveOpNs = 2.0e7;
/// 输入表下标：掩码取模
inline size_t tableIndex(int64_t i)
{
    return static_cast<size_t>(i) & (kTableSize - 1);
}

/// 两个时刻之间的纳秒数
inline double timedNs(const BenchClock::time_point& t0, const BenchClock::time_point& t1)
{
    return std::chrono::duration<double, std::nano>(t1 - t0).count();
}

/// 死代码消除挡板：volatile 写入不可被省略或合并 ⇒ 被测调用必被保留
class Sink {
public:
    void add(double v) { value_ = value_ + v; }
    double total() const { return value_; }

private:
    volatile double value_ = 0.0;
};

/// 确定性输入源（LCG）：同一 seed ⇒ 同一序列 ⇒ 跨平台逐位可复现（03 篇 §6）
class Rng {
public:
    explicit Rng(uint64_t seed) : state_(seed) {}

    uint64_t next()
    {
        state_ = (state_ * 6364136223846793005ULL) + 1442695040888963407ULL;
        return state_ >> 11;
    }

    /// [0, 1) 均匀分布
    double uniform()
    {
        return static_cast<double>(next()) * (1.0 / 9007199254740992.0);
    }

    /// [lo, hi) 均匀分布
    double range(double lo, double hi) { return lo + ((hi - lo) * uniform()); }

private:
    uint64_t state_;
};

/// 报告表：收集行，最后统一输出（只输出表，不输出日志）
///
/// ⚠ **比较键的构成（本文件唯一的格式决策点）**：`tools/gates/benchgate.py` 的
///   比较键取**第 1 列**（`key = parts[0]`），同键多行**取 min**。若第 1 列只写
///   族号（如 "B-01"），则同一族的多个套件会**塌成一个键**⇒ 门禁只保护该族
///   **最快的那个套件**（其余套件回退 50% 也看不见）⇒ **假绿**。
///   故本表第 1 列写成 **`<族号>.<套件名>`**（如 `B-01.exp_scalar`）：
///   族号仍是主前缀（可按族 grep、可按 18 篇 §2 的 B-xx 对账），而**每个套件
///   都有独立键** ⇒ 门禁逐套件判回退。族内其它读数（GFLOPS / 比例 / 次数）
///   走**注释行**（读数保留、基线也保留，但不参与"耗时回退比例"计算——那不是
///   耗时量纲）。**此口径与 18 篇 §2「一个 B-xx 一个族」的张力已登记为待裁项**
///   （见交付报告）：若裁定为"每族只留一个主套件"，只需把本文件的键合成改成
///   纯族号，其余代码不动。
class Report {
public:
    /// 时间读数（**数据行**：门禁按回退比例可比）
    void addTime(const char* id, const char* suite, double ns)
    {
        rows_.push_back(Row{composeKey(id, suite), suite, ns, "ns", true});
        diag(id, suite, ns, "ns");
    }

    /// 非时间读数（**注释行**：读数保留，不参与回退比例计算）
    void addMetric(const char* id, const char* suite, double value, const char* unit)
    {
        rows_.push_back(Row{composeKey(id, suite), suite, value, unit, false});
        diag(id, suite, value, unit);
    }

    /// 说明行（注释行）：诚实登记未测项与口径
    void addNote(const std::string& text) { notes_.push_back(text); }

    /// 输出到 stdout：数据行在前，说明行在后
    void flush() const
    {
        for (const Row& r : rows_) {
            if (r.isData) {
                std::printf("%s | %s | %.10g | %s\n", r.key.c_str(), r.suite.c_str(), r.value,
                            r.unit.c_str());
            } else {
                std::printf("# %s | %s | %.10g | %s\n", r.key.c_str(), r.suite.c_str(), r.value,
                            r.unit.c_str());
            }
        }
        for (const std::string& n : notes_) {
            std::printf("# %s\n", n.c_str());
        }
    }

private:
    struct Row {
        std::string key;
        std::string suite;
        double value;
        std::string unit;
        bool isData;
    };

    /// 键合成：族号 + "." + 套件名（见类注释的说明）
    static std::string composeKey(const char* id, const char* suite)
    {
        return std::string(id) + "." + std::string(suite);
    }

    /// 诊断行：**一律走 stderr**（stdout 只有报告表；bench/Main.cpp 的契约）
    /// @note 用途：定位"哪个套件把整轮跑拖长"（诊断信息不该混进报告表）
    static void diag(const char* id, const char* suite, double value, const char* unit)
    {
        std::fprintf(stderr, "[bench] %s.%s = %.6g %s\n", id, suite, value, unit);
    }

    std::vector<Row> rows_;
    std::vector<std::string> notes_;
};

/// 跑一轮 fn(iters) 并返回耗时（ns）
template <typename F>
double runOnce(F& fn, int64_t iters)
{
    const BenchClock::time_point t0 = BenchClock::now();
    fn(iters);
    const BenchClock::time_point t1 = BenchClock::now();
    return timedNs(t0, t1);
}

/// best-of-N 的每操作耗时（ns/op）
///
/// @param fn      被测负载：fn(iters) 执行 iters 次被测操作
/// @param minIters 每次测量的最少迭代数（被测操作本身很重时取 1）
/// @param reps    正式测量的重复轮数（取最小值；18 篇 §1.2 要求 N >= 3）
/// @note ① 预热（一次不计时）⇒ 排掉首调的缓存/分支预测污染；
///        ② 窗口自适应 ⇒ 单轮太短时放大迭代数（短测量被计时器量化噪声支配）；
///        ③ 多轮取 min ⇒ 抗调度噪声；重操作（见 kExpensiveOpNs）只测一轮。
template <typename F>
double bestPerOpNs(F& fn, int64_t minIters = 1, int reps = 3)
{
    const int64_t start = (minIters > 0) ? minIters : 1;
    fn(start);                                     // ① 预热
    int64_t iters = start;
    double window = runOnce(fn, iters);            // ② 标定
    while ((window < kMinWindowNs) && (iters < kMaxIters)) {
        iters = (iters > (kMaxIters / 4)) ? kMaxIters : iters * 4;
        window = runOnce(fn, iters);
    }
    double best = window;                          // ③ 正式测量取 min
    int effReps = reps;
    if ((window / static_cast<double>(iters)) > kExpensiveOpNs) {
        effReps = 1;                               // 重操作：只留一次观测
    }
    for (int r = 1; r < effReps; ++r) {
        const double t = runOnce(fn, iters);
        if (t < best) {
            best = t;
        }
    }
    return best / static_cast<double>(iters);
}

/// 标量吞吐的统一测量：call(i, bad, firstBad) 返回本次的函数值，bad 记录失败次数，
/// firstBad 记录**首个**失败状态码
///
/// @note **失败即不出读数**：调用返回非 XM_OK 时只累加失败计数 ⇒ 该套件**不**
///       进报告表。宁可少一行，也不要假一行（18 篇 §1.4 的诚实登记精神）。
///       失败说明行带上状态码文本 ⇒ 能直接看出"为什么没读数"。
template <typename F>
void measureScalar(Report& rep, const char* id, const char* suite, F&& call)
{
    Sink sink;
    int64_t bad = 0;
    XmStatus firstBad = XM_OK;
    auto fn = [&](int64_t iters) {
        for (int64_t i = 0; i < iters; ++i) {
            const double v = call(i, bad, firstBad);
            sink.add(v);
        }
    };
    const double ns = bestPerOpNs(fn);
    if (bad == 0) {
        rep.addTime(id, suite, ns);
    } else {
        rep.addNote(failNote(id, suite, "调用失败", firstBad));
    }
}

}  // namespace xmbench

#endif /* XMATH_BENCH_HARNESS_H */
