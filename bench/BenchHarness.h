/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BenchHarness.h
 *  模块:   bench（基准 harness） / harness（计时与报告基元）
 *  职责:   降噪计时（固定工作量 + 预热 + 多次重复取中位）、原始读数留痕、
 *          防死代码消除的累加器、报告表输出、确定性输入源
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **时钟源换成 CLOCK_MONOTONIC_RAW，并把每轮墙钟与 CPU 时间同时留痕**：
 *      18 篇 §1.1 记「频率漂移是最大噪声源」，而 `steady_clock` 走的是
 *      CLOCK_MONOTONIC（会被 NTP 调频逐步 slew）⇒ 长时间测量会把系统时钟
 *      校正摊进读数里。CLOCK_MONOTONIC_RAW 不受 slew 影响，且与 CPU 频率
 *      无关 ⇒ 它是「测机器」而不是「测挂钟」的更干净口径。
 *      ★ **同时记 CPU 时间是本轮降噪的关键**（不是冗余）：机器是多项目共用机
 *      ⇒ 外部负载只会让进程**被调度出去**（墙钟变长、CPU 时间不变），而不是让
 *      代码变慢 ⇒ 只要把「墙钟 − CPU」这一项量出来，就能把**外部干扰**与
 *      **真实代码变慢**分开判别。���有这一项，噪声归因就只是猜。
 *
 *      **聚合口径从「多轮取 min」改成「多轮取中位（median）」**：min 是**最乐
 *      观**的那一次，既会被单次的频率尖峰拉低（乐观偏置 ⇒ 比值的分母失真），
 *      又在右偏噪声下方差最大；中位数是稳健位置统计量，样本数够时收敛快且
 *      **不偏向任何一侧**。min 与 max 仍然**一并留痕**（见 `# raw` 行）⇒ 事后
 *      可离线复算任意聚合口径，不把选择权锁死在一次实现里。
 *      ⚠ 口径变更对 18 篇 §1.2「best-of-N 取 min」是**契约级变更** ⇒ 已按
 *      01 篇 §9 第 9 条在交付报告的「请求负责人代改」中登记，**本文件不单方面
 *      改写契约文档**。
 *
 *      **防死代码消除是本头存在的头号理由**：库函数在 LTO 下可能被整体外提或
 *      消掉（结果只写进局部变量 ⇒ 调用无副作用 ⇒ 整段消失）⇒ 基准读数变成 0 ⇒
 *      **假绿**（这是基准最常见的假绿来源，18 篇 §1.4 的"防作弊"精神同样适用
 *      于基准自身）。故本头提供 `Sink`：volatile 成员，编译器**不得**省略或
 *      合并对它的写入 ⇒ 被测调用必被保留。累加器是**函数内局部对象**，
 *      不引入任何文件作用域可变状态（01 篇 §6）。
 *
 *      **不引入第三方依赖**（ADR-3 零强制外部依赖）：计时只用 `<chrono>` 与
 *      POSIX `clock_gettime`，**不得**引入 Google Benchmark 之类（01 篇 §8）。
 *
 *      **时间单位行与非时间单位行分两种形态**：门禁按「回退比例」判定，而
 *      回退比例只对**耗时**有意义 ⇒ 时间读数走**数据行**（门禁可比），
 *      GFLOPS / 比例 / 次数走**注释行**（读数照常保留，但不参与比值计算；
 *      且 `--update` 生成的基线会原样带上这些注释行，信息不丢）。
 *------------------------------------------------------------------------------
 *  依赖:   仅标准库（<chrono> / <cstdint> / <cstdio> / <string> / <vector>）
 *          与 POSIX（clock_gettime / sched_setaffinity；非 POSIX 平台降级）
 *  导出:   xmbench::Report / Sink / Rng / BenchReading / ClockName /
 *          timedNs / runOnce / bestPerOpNs / measureScalar / pinToCpu
 *  不变量: ① 报告表每一行形如 `B-xx | <suite> | <value> | <unit>`（4 段、竖线分隔）；
 *          ② stdout 只有报告表，诊断信息一律走 stderr（bench/Main.cpp 的契约）；
 *          ③ 无文件作用域可变状态；④ 计时用 CLOCK_MONOTONIC_RAW（POSIX）
 *             或 steady_clock（非 POSIX）；⑤ 每条耗时数据行都伴随一条
 *             `# work`（工作量口径）与 R 条 `# raw`（逐轮原始读数）
 *  线程:   reentrant（全部为局部对象与纯函数）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-25  rev2 降噪改造：CLOCK_MONOTONIC_RAW + CPU 时间对照 +
 *                        多轮取中位（min/max 一并留痕）+ `# work`/`# raw`
 *                        原始读数行 + 绑核原语（pinToCpu）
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

#if defined(__linux__)
#  include <sched.h>
#  include <time.h>
#  include <unistd.h>
#  define XM_BENCH_POSIX 1
#else
#  define XM_BENCH_POSIX 0
#endif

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

/// 退化的单调时钟（非 POSIX 平台）：不受系统时间调整影响
using BenchClock = std::chrono::steady_clock;

/// 单轮计时的窗口下限（ns）：短于此值 ⇒ 噪声占比过高 ⇒ 放大迭代数
constexpr double kMinWindowNs = 1.0e6;
/// 迭代数上限（防止病态输入把单轮拖到不可接受）
constexpr int64_t kMaxIters = 1 << 22;
/// 正式测量的重复轮数（18 篇 §1.2 要求 N >= 3；取 7 兼顾稳健性与整轮耗时）
constexpr int kDefaultReps = 7;
/// 单次测量最多保留的逐轮读数（定长 ⇒ 读数结构体不触发堆分配）
constexpr int kMaxReps = 32;
/// 输入表长度（2 的幂 ⇒ 取模用掩码，无除法开销）
constexpr size_t kTableSize = 1024;
/// **重操作**阈值（ns/次）：单次操作超过它 ⇒ 不再重复测量
/// @note 理由：像"n=512 的 QR"（实测 ~1.85 s/次）、"n=1000 的 Delaunay"
///       （实测 ~0.87 s/次）这类套件，重复多遍会把**整轮基准**拖到分钟级
///       （CI 要连跑 3 次采样）⇒ 重操作只留一次观测。
constexpr double kExpensiveOpNs = 2.0e7;

/// 输入表下标：掩码取模
inline size_t tableIndex(int64_t i)
{
    return static_cast<size_t>(i) & (kTableSize - 1);
}

/// 时钟源名称（写进报告头：构型与时钟源不报 ⇒ 读数不可解释）
inline const char* clockName()
{
#if XM_BENCH_POSIX
    return "CLOCK_MONOTONIC_RAW";
#else
    return "steady_clock";
#endif
}

/// 当前时刻（ns）：POSIX 下用 CLOCK_MONOTONIC_RAW（不受 NTP slew 影响）
inline double rawNowNs()
{
#if XM_BENCH_POSIX
    struct timespec ts;
    (void)clock_gettime(CLOCK_MONOTONIC_RAW, &ts);
    return static_cast<double>(ts.tv_sec) * 1.0e9 + static_cast<double>(ts.tv_nsec);
#else
    return std::chrono::duration<double, std::nano>(BenchClock::now().time_since_epoch()).count();
#endif
}

/// 进程已消耗的 CPU 时间（ns）：**外部负载判别的对照量**
/// @note 进程被调度出去时，墙钟继续走而本项几乎不走 ⇒ 两者之差即"被抢走的时间"
inline double cpuNowNs()
{
#if XM_BENCH_POSIX
    struct timespec ts;
    (void)clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return static_cast<double>(ts.tv_sec) * 1.0e9 + static_cast<double>(ts.tv_nsec);
#else
    return rawNowNs();
#endif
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

/// 一次测量的完整读数（**主读数 + 逐轮原始值 + 工作量口径**）
///
/// @note 为什么要有这个结构：噪声归因需要三样东西同时在手 ——
///       ① 聚合后的主读数（门禁可比）；② **逐轮**墙钟与 CPU 时间（进程内抖动
///       与外部负载的判别证据）；③ 工作量（迭代次数与轮数）⇒ 基线里若缺 ③，
///       读数就不可解释（18 篇 §6）。
struct BenchReading {
    double nsPerOp = 0.0;     ///< 主读数（每操作 ns；聚合口径见 aggName()）
    double minNsPerOp = 0.0;  ///< 逐轮最小值（最乐观的一次，留痕备查）
    double medNsPerOp = 0.0;  ///< 逐轮中位数（**主读数**）
    double maxNsPerOp = 0.0;  ///< 逐轮最大值（最悲观的一次，留痕备查）
    double cpuNsPerOp = 0.0;  ///< 逐轮 CPU 时间的每操作值（中位）—— 外部负载对照量
    int64_t iters = 0;        ///< **工作量**：每轮迭代次数
    int reps = 0;             ///< 实际计时轮数
    double windowNs = 0.0;    ///< 标定得到的单轮窗口（ns）
    double wallNs[kMaxReps] = {0.0};  ///< 逐轮墙钟耗时（整轮 ns）
    double cpuNs[kMaxReps] = {0.0};   ///< 逐轮 CPU 时间（整轮 ns）
};

/// 聚合口径名称（写进报告头与基线 ⇒ 口径必须可追溯）
///
/// @note ★ **口径 = `min`**（18 篇 §1.2「**best-of-N 取 min**（N ≥ 3）」+ §6 验收锚点
///   「`tools/benchgate.py` 以 15% 回退阈值、**best-of-N 取 min** 运行」）。
///   此前本函数返回 `"median"` ⇒ **实现偏离契约** ⇒ 已由负责人订正（28 篇 **D-130**）。
///   @note **为什么取 min 而不是中位**：同一进程内连续多轮测同一件事时，**被调度出去的那几轮
///   必然更慢** ⇒ 取 min = 取「最少受干扰的那一次」⇒ 噪声最小 ⇒ **15% 阈值判据最灵敏**；
///   中位会把被抢占的样本计进读数 ⇒ 读数系统性偏高 ⇒ **回退被低估**（更不容易判红）⇒
///   与 18 篇 §1.2「单次采样会被调度噪声支配」的立意相反。
///   @note ⚠ **与门禁的跨采样聚合不是一回事**：本口径是**进程内**（N 轮取 min）；
///   `tools/gates/benchgate.py` 的 `--aggregate` 是**跨采样**（多份独立进程采样取中位）⇒
///   跨采样取 min 会挑中「12 次里最走运的那一次」⇒ 基线**系统性偏乐观** ⇒ 回退比值天然偏大
///   ⇒ 假红 ⇒ 故跨采样维持 median（门禁侧的理由写在其 `--aggregate` 帮助文本里）。
inline const char* aggName()
{
    return "min";
}

/// 小数组的中位数（就地插入排序；元素个数很少 ⇒ 不值得引入 <algorithm>）
inline double medianOf(const double* v, int n)
{
    if (n <= 0) {
        return 0.0;
    }
    double tmp[kMaxReps];
    for (int i = 0; i < n; ++i) {
        tmp[i] = v[i];
    }
    for (int i = 1; i < n; ++i) {
        const double key = tmp[i];
        int j = i - 1;
        while (j >= 0 && tmp[j] > key) {
            tmp[j + 1] = tmp[j];
            --j;
        }
        tmp[j + 1] = key;
    }
    if ((n % 2) == 1) {
        return tmp[n / 2];
    }
    return 0.5 * (tmp[n / 2 - 1] + tmp[n / 2]);
}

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
    /// 时间读数（**数据行**：门禁按回退比例可比）+ 工作量与逐轮原始读数留痕
    void addTime(const char* id, const char* suite, const BenchReading& r)
    {
        rows_.push_back(Row{composeKey(id, suite), suite, r.nsPerOp, "ns", true});
        diag(id, suite, r.nsPerOp, "ns");
        emitMeta(id, suite, r);
    }

    /// **缩放**后的耗时读数（由测量值按**固定比例**换算，如"每元素耗时""每步耗时"）
    /// @param r    原始测量读数（nsPerOp = 每次被测调用的 ns）
    /// @param scale 换算比例（**常量**：工作量口径的一部分 ⇒ 原始读数与工作量
    ///               元信息仍然成立，故仍带 `# work` / `# raw` 留痕）
    void addTimeScaled(const char* id, const char* suite, const BenchReading& r, double scale)
    {
        rows_.push_back(Row{composeKey(id, suite), suite, r.nsPerOp * scale, "ns", true});
        diag(id, suite, r.nsPerOp * scale, "ns");
        emitMeta(id, suite, r);
    }

    /// 非时间读数（**注释行**：读数保留，不参与回退比例计算）
    void addMetric(const char* id, const char* suite, double value, const char* unit)
    {
        rows_.push_back(Row{composeKey(id, suite), suite, value, unit, false});
        diag(id, suite, value, unit);
    }

    /// 时间量纲的**非可比**读数（如每步耗时、总量）：读数保留且带原始留痕
    void addMetric(const char* id, const char* suite, const BenchReading& r, const char* unit)
    {
        rows_.push_back(Row{composeKey(id, suite), suite, r.nsPerOp, unit, false});
        diag(id, suite, r.nsPerOp, unit);
        emitMeta(id, suite, r);
    }

    /// 说明行（注释行）：诚实登记未测项与口径
    void addNote(const std::string& text) { notes_.push_back(text); }

    /// 输出到 stdout：数据行在前，元信息行在后，说明行最后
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
        for (const std::string& m : meta_) {
            std::printf("%s\n", m.c_str());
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

    /// 元信息行：**工作量口径**（`# work`）与**逐轮原始读数**（`# raw`）
    /// @note 逐轮行同时给墙钟与 CPU 时间 ⇒ 外部负载（被调度出去）与真实
    ///       代码变慢可以分开判别（见文件头说明段）。
    void emitMeta(const char* id, const char* suite, const BenchReading& r)
    {
        const std::string key = composeKey(id, suite);
        std::string work = "# work | " + key + " | iters=" + std::to_string(r.iters) +
                           " reps=" + std::to_string(r.reps) +
                           " window_ns=" + std::to_string(static_cast<long long>(r.windowNs)) +
                           " agg=" + aggName();
        meta_.push_back(work);
        for (int i = 0; i < r.reps; ++i) {
            char buf[192];
            std::snprintf(buf, sizeof(buf), "# raw | %s | %d | %.0f | %.0f", key.c_str(), i,
                          r.wallNs[i], r.cpuNs[i]);
            meta_.push_back(std::string(buf));
        }
    }

    std::vector<Row> rows_;
    std::vector<std::string> meta_;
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

/// 一次测量：**固定工作量 + 预热 + 多轮重复**，产出完整读数
///
/// @param fn      被测负载：fn(iters) 执行 iters 次被测操作
/// @param minIters 每次测量的最少迭代数（被测操作本身很重时取 1）
/// @param reps    正式测量的重复轮数（18 篇 §1.2 要求 N >= 3）
/// @return BenchReading：主读数（中位）+ 逐轮原始值 + 工作量口径
/// @note ① 预热（一次不计时）⇒ 排掉首调的缓存/分支预测污染；
///        ② 窗口自适应 ⇒ 单轮太短时放大迭代数（短测量被计时器量化噪声支配），
///           **工作量以迭代次数为单位固定下来**（不是"测固定时长"）⇒ ns/op
///           天然跨进程可比；
///        ③ 多轮重复 ⇒ 逐轮原始值全部留痕（`# raw`），事后可离线复算任意
///           聚合口径；
///        ④ 主读数取**中位**（min/max 一并留痕）⇒ 抗单轮尖峰；
///        ⑤ 重操作（见 kExpensiveOpNs）只测一轮。
template <typename F>
BenchReading bestPerOpNs(F& fn, int64_t minIters = 1, int reps = kDefaultReps)
{
    BenchReading out;
    out.iters = (minIters > 0) ? minIters : 1;

    /* ① 预热（一次不计时） */
    fn(out.iters);

    /* ② 标定：把单轮拉到 >= kMinWindowNs（工作量随之固定在某个迭代数上） */
    double window = runOnce(fn, out.iters);
    while ((window < kMinWindowNs) && (out.iters < kMaxIters)) {
        out.iters = (out.iters > (kMaxIters / 4)) ? kMaxIters : out.iters * 4;
        window = runOnce(fn, out.iters);
    }
    out.windowNs = window;

    /* ③ 正式测量：R 轮，每轮同时记墙钟与 CPU 时间 */
    int effReps = reps;
    if ((window / static_cast<double>(out.iters)) > kExpensiveOpNs) {
        effReps = 1;                               /* 重操作：只留一次观测 */
    }
    if (effReps > kMaxReps) {
        effReps = kMaxReps;
    }
    if (effReps < 1) {
        effReps = 1;
    }
    for (int r = 0; r < effReps; ++r) {
        const double cpu0 = cpuNowNs();
        const double wall0 = rawNowNs();
        fn(out.iters);
        const double wall1 = rawNowNs();
        const double cpu1 = cpuNowNs();
        out.wallNs[r] = wall1 - wall0;
        out.cpuNs[r] = cpu1 - cpu0;
        out.reps = r + 1;
    }

    /* ④ 聚合：主读数取**最小**（18 篇 §1.2 的 best-of-N 取 min）；中位/最大一并留痕
     *    （可离线复算其它口径）⇒ ★ 墙钟与 CPU 时间**同口径**（都用 min）⇒ 噪声归因
     *    「外部抢占 vs 频率漂移」的两条对照量才可比（口径不同则该对照失效）。 */
    double perOp[kMaxReps];
    double cpuPerOp[kMaxReps];
    for (int r = 0; r < out.reps; ++r) {
        perOp[r] = out.wallNs[r] / static_cast<double>(out.iters);
        cpuPerOp[r] = out.cpuNs[r] / static_cast<double>(out.iters);
    }
    out.medNsPerOp = medianOf(perOp, out.reps);
    out.minNsPerOp = perOp[0];
    out.maxNsPerOp = perOp[0];
    double cpuMin = cpuPerOp[0];
    for (int r = 1; r < out.reps; ++r) {
        if (perOp[r] < out.minNsPerOp) {
            out.minNsPerOp = perOp[r];
        }
        if (perOp[r] > out.maxNsPerOp) {
            out.maxNsPerOp = perOp[r];
        }
        if (cpuPerOp[r] < cpuMin) {
            cpuMin = cpuPerOp[r];
        }
    }
    out.cpuNsPerOp = cpuMin;
    out.nsPerOp = out.minNsPerOp;   /* ★ 主读数 = 最小（契约口径，见 aggName()） */
    return out;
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
    const BenchReading r = bestPerOpNs(fn);
    if (bad == 0) {
        rep.addTime(id, suite, r);
    } else {
        rep.addNote(failNote(id, suite, "调用失败", firstBad));
    }
}

/// 把本进程绑到**一个** CPU（`sched_setaffinity`）
///
/// @param cpu 目标 CPU 号；负数 ⇒ 不绑核
/// @return 实际生效的 CPU 号；负数 ⇒ 未绑核（或绑核失败）
/// @note 绑核**会让读数变慢**（丢掉多核带来的缓存/预取并行），但**读数更稳**
///       （不再被调度器在核间搬家）⇒ 这是一笔"用绝对速度换可复现性"的交易，
///       本 harness 取后者（18 篇 §1.1「频率漂移是最大噪声源」）。
/// @note 非 POSIX 平台直接返回负数（不绑核）⇒ 降级而不是假装绑上了。
inline int pinToCpu(int cpu)
{
#if XM_BENCH_POSIX
    if (cpu < 0) {
        return -1;
    }
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(static_cast<unsigned>(cpu), &set);
    if (sched_setaffinity(0, sizeof(set), &set) != 0) {
        return -1;
    }
    return cpu;
#else
    (void)cpu;
    return -1;
#endif
}

}  // namespace xmbench

#endif /* XMATH_BENCH_HARNESS_H */
