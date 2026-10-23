/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestSparseBandBsr.cpp
 *  模块:   tests/Unit/Sparse（L4 稀疏与图）/ bandbsr（带状 / 块稀疏套件）
 *  职责:   带状与块稀疏存储的分配、读写、结构校验与失败契约的断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 参照侧与被测侧异路**：带状 / 块稀疏的参照是**稠密小矩阵 + 手写三元组**
 *      （`RefDense`），被测是"对角线寻址"与"块级 rowPtr + colIdx"⇒ 两条**不同**
 *      的寻址路径 ⇒ 参照不是被测的影子（26 篇 A-041 / A-050 的教训：自研参照侧
 *      自己算错、却把正确的实现判成错）。参照侧另有**自校验**（`RefSelfCheck`）⇒
 *      参照坏了先红，而不是把被测判红。
 *
 *      **R2 取值一律精确可表示**（整数 / 半整数）⇒ 参照与被测可以**逐位**比对，
 *      不用"差不多相等"的容差（26 篇 A-040 的教训：容差没有出处 = 橡皮图章）。
 *
 *      **R3 失败路径的字节级守值**：出参先填 `0xA5` 哨兵字节 ⇒ 能分辨"写了 0"
 *      与"根本没写"（22 篇 §3.1）；带 / 块缓冲在失败写入前后**逐字节**比对。
 *
 *      **R4 分配失败用注入分配器造**：Core 的分配器可注入（`XmMem_SetAllocator`）
 *      ⇒ 注入"任何分配都失败"的分配器即可把 OOM 路径变成**可执行**的；并用
 *      **确实会分配**的入口作**注入生效的对照**（防止"仍 XM_OK"退化成空断言）。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Mem.h、XMath/Core/Precision.h、
 *           XMath/Core/Status.h、XMath/Sparse/Formats.h
 *  导出:   XmTest_SparseBandBsr_Run
 *  不变量: ① 失败路径不写任何出参；② 带外元素读出恒为 0；③ 块稀疏块行内列索引
 *          严格升序；④ 带状 `ld >= max(cols, lower + upper + 1)`
 *  线程:   单线程（测试工具）；**不得并行**（`XmMem_SetAllocator` 是进程级写）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  交付真实套件（整体替换负责人预登记的占位桩；R7 波次 L4 路权）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Sparse/Formats.h"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

namespace {

/// 哨兵字节模式：`0xA5` ⇒ 与"全 0"可区分（能分辨"写了 0"与"根本没写"）
const unsigned char kSentinelByte = 0xA5u;

/// 结构体字段的哨兵值（失败时不得被改写）
constexpr uint32_t kStructSentinel = 0xDEADBEEFu;

/// 容差来源（数值断言**强制**注明出处；空串即判失败）
const char* const kTolExact = "取值精确可表示（整数 / 半整数）⇒ 期望逐位相等，容差 0";

/* ── 字节级守值工具 ───────────────────────────────────────────────────────────*/

/// 把一个 double 的字节填成哨兵模式
void FillSentinelDouble(double* v)
{
    std::memset(v, static_cast<int>(kSentinelByte), sizeof(double));
}

/// 两个 double 是否**逐字节**相同（整数比较，不触碰浮点 `==` 纪律）
bool SameBits(double a, double b)
{
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

/* ── 注入分配器（造"分配失败"的唯一手段） ────────────────────────────────────
 * Core 的分配器**可注入**（`XmMem_SetAllocator`）⇒ 注入一个"任何分配都失败"
 * 的分配器即可把分配失败路径变成**可执行**的。
 * ⚠ **分配器是进程级写** ⇒ 本套件**不得并行**（`xmath_tests` 单进程串行跑套件
 *   ⇒ 符合），且**必须还原** ⇒ 用 RAII 守卫（不用裸 `if` ⇒ 断言失败时也不把
 *   失败分配器留在全局）。
 * ⚠ 策略开关放在**调用方的栈上**、经 `user` 传给分配器 ⇒ 无文件作用域可变状态。
 */

/// 注入分配器的行为策略
struct AllocPolicy {
    bool   failAll;   ///< true = 任何分配都失败
    size_t failAbove; ///< > 此字节数的分配失败（`failAll` 为 false 时生效）
};

/// 注入的分配器：释放路径（size == 0）**照常放行**，否则按策略放行 / 失败
/// @note 释放必须放行：否则失败路径上"释放已分配的块"会变成泄漏（ASan 当场判红）。
void* TestAlloc(void* ptr, size_t size, void* user)
{
    const AllocPolicy* pol = static_cast<const AllocPolicy*>(user);
    if (size == 0u) {
        std::free(ptr);
        return nullptr;
    }
    if ((pol != nullptr) && (pol->failAll || (size > pol->failAbove))) {
        return nullptr;
    }
    if (ptr != nullptr) {
        return std::realloc(ptr, size);
    }
    return std::malloc(size);
}

/// 分配器守卫：RAII ⇒ 离开作用域必还原（`XmMem_SetAllocator` 是进程级写）
class AllocGuard {
public:
    explicit AllocGuard(AllocPolicy& policy) : policy_(&policy)
    {
        XmMem_SetAllocator(&TestAlloc, policy_);
    }
    ~AllocGuard()
    {
        XmMem_SetAllocator(nullptr, nullptr);   // 还原默认分配器（并清掉 user 上下文）
    }
    AllocGuard(const AllocGuard&) = delete;
    AllocGuard& operator=(AllocGuard&) = delete;

private:
    AllocPolicy* policy_;
};

/* ── 参照侧（**异路**：稠密小矩阵 + 手写三元组） ─────────────────────────────*/

/// 参照：稠密小矩阵（**行主序的稠密数组** —— 与被测的对角线 / 块级寻址异路）
struct RefDense {
    int64_t              rows = 0;
    int64_t              cols = 0;
    std::vector<double>  cells;

    /// 取元素（越界返回 0）
    double At(int64_t i, int64_t j) const
    {
        if ((i < 0) || (i >= rows) || (j < 0) || (j >= cols)) {
            return 0.0;
        }
        return cells[static_cast<size_t>((i * cols) + j)];
    }

    /// 置元素
    void Put(int64_t i, int64_t j, double v)
    {
        cells[static_cast<size_t>((i * cols) + j)] = v;
    }
};

/// 参照：由**手写三元组**构造稠密矩阵（不经过任何带状 / 块级寻址公式）
RefDense RefDenseFromTriples(int64_t rows, int64_t cols, const int64_t* ri, const int64_t* ci,
                             const double* vv, size_t n)
{
    RefDense d;
    d.rows = rows;
    d.cols = cols;
    d.cells.assign(static_cast<size_t>(rows * cols), 0.0);
    for (size_t k = 0; k < n; ++k) {
        d.Put(ri[k], ci[k], vv[k]);
    }
    return d;
}

/// 参照：**带内判据**（独立公式 `-upper <= i - j <= lower` —— 不是被测的寻址公式）
bool RefInBand(int64_t i, int64_t j, int64_t lower, int64_t upper)
{
    const int64_t diag = i - j;
    return ((diag >= -upper) && (diag <= lower));
}

/// 参照：**块定位**（独立公式 `bi = i / blockRows`、`li = i % blockRows`）
void RefBlockOf(int64_t i, int64_t j, int64_t blockRows, int64_t blockCols, int64_t* bi, int64_t* bj,
                int64_t* li, int64_t* lj)
{
    *bi = i / blockRows;
    *bj = j / blockCols;
    *li = i % blockRows;
    *lj = j % blockCols;
}

/// 参照侧**自校验**：用已知闭式答案验证参照自身（失败即判据失效）
bool RefSelfCheck()
{
    // ① 稠密参照：手写三元组落在正确单元
    {
        const int64_t ri[3] = {0, 1, 2};
        const int64_t ci[3] = {1, 0, 2};
        const double  vv[3] = {1.5, -2.5, 3.5};
        const RefDense d = RefDenseFromTriples(3, 3, ri, ci, vv, 3);
        if ((d.rows != 3) || (d.cols != 3)) {
            return false;
        }
        if (!SameBits(d.At(0, 1), 1.5)) {
            return false;
        }
        if (!SameBits(d.At(1, 0), -2.5)) {
            return false;
        }
        if (!SameBits(d.At(2, 2), 3.5)) {
            return false;
        }
        if (!SameBits(d.At(0, 0), 0.0)) {
            return false;   // 未登记的单元恒为 0
        }
        if (!SameBits(d.At(9, 9), 0.0)) {
            return false;   // 越界读出 0
        }
    }
    // ② 带内判据：下带 2 条、上带 1 条
    {
        if (!RefInBand(0, 0, 2, 1)) {
            return false;
        }
        if (!RefInBand(2, 0, 2, 1)) {
            return false;   // 下带第 2 条
        }
        if (!RefInBand(0, 1, 2, 1)) {
            return false;   // 上带第 1 条
        }
        if (RefInBand(3, 0, 2, 1)) {
            return false;   // 超出下带
        }
        if (RefInBand(0, 2, 2, 1)) {
            return false;   // 超出上带
        }
    }
    // ③ 块定位：2×2 块下的 (3,2) ⇒ 块 (1,1)、局部 (1,0)
    {
        int64_t bi = 0;
        int64_t bj = 0;
        int64_t li = 0;
        int64_t lj = 0;
        RefBlockOf(3, 2, 2, 2, &bi, &bj, &li, &lj);
        if ((bi != 1) || (bj != 1) || (li != 1) || (lj != 0)) {
            return false;
        }
    }
    return true;
}

/* ── 块稀疏结构的**手工装配器**（测试侧编码器：与被测的解码器异路） ─────────*/

/// 块稀疏结构的测试侧编码器：按"块级 rowPtr + colIdx + 稠密块"逐项写入
/// @note 与被测的解码器**异路**：这里写的是"块号 → 块内偏移"的编码，
///       被测做的是"逻辑坐标 → 块号 → 块内偏移"的解码。
struct BsrBuilder {
    XmSparseBsr              b = {};
    int64_t                  perBlock = 0;
    int64_t                  used = 0;
    std::vector<int64_t>     blockRowOf;   ///< 每个块的块行号
    std::vector<int64_t>     blockColOf;   ///< 每个块的块列号

    /// 分配结构（容量语义）
    XmStatus Begin(int64_t blockRows, int64_t blockCols, int64_t logicalRows, int64_t logicalCols,
                   int64_t capacity)
    {
        const XmStatus st = XmSparse_BsrAlloc(&b, blockRows, blockCols, logicalRows, logicalCols,
                                              capacity, XM_INDEX_I64);
        if (!XM_SUCCEEDED(st)) {
            return st;
        }
        perBlock = blockRows * blockCols;
        return XM_OK;
    }

    /// 登记一个非空块（**必须按 (bi,bj) 升序**追加 ⇒ 块行内 colIdx 严格升序）
    XmStatus AddBlock(int64_t bi, int64_t bj)
    {
        if (used >= b.colIdx.count) {
            return XM_BAD_PARAM;
        }
        blockRowOf.push_back(bi);
        blockColOf.push_back(bj);
        ++used;
        return XM_OK;
    }

    /// 写块内元素（局部坐标）
    void SetLocal(int64_t k, int64_t li, int64_t lj, double v)
    {
        b.blockValues[(k * perBlock) + (li * b.blockCols) + lj] = v;
    }

    /// 回填块行指针（计数 → 前缀和）与块列索引，并写实际块数
    XmStatus Finish()
    {
        const int64_t blockRowCount = b.rowPtr.count - 1;
        int64_t* rp = static_cast<int64_t*>(b.rowPtr.data);
        int64_t* ci = static_cast<int64_t*>(b.colIdx.data);
        for (int64_t br = 0; br <= blockRowCount; ++br) {
            rp[br] = 0;
        }
        for (int64_t k = 0; k < used; ++k) {
            const int64_t br = blockRowOf[static_cast<size_t>(k)];
            if ((br < 0) || (br >= blockRowCount)) {
                return XM_BAD_PARAM;
            }
            rp[br + 1] += 1;
            ci[k] = blockColOf[static_cast<size_t>(k)];
        }
        for (int64_t br = 1; br <= blockRowCount; ++br) {
            rp[br] += rp[br - 1];   // 前缀和
        }
        b.nnzBlocks = used;
        return XM_OK;
    }

    /// 释放
    void Release()
    {
        XmSparse_BsrFree(&b);
    }
};

/* ── ① 带状：分配 / 释放 ───────────────────────────────────────────────────*/

void RunBandAllocFree(xmt::Case& c)
{
    XmSparseBand b = {};
    c.Status(XmSparse_BandAlloc(nullptr, 4, 4, 1, 1), XM_BAD_PARAM, "BandAlloc 空出参判坏参数");
    c.Status(XmSparse_BandAlloc(&b, -1, 4, 1, 1), XM_BAD_PARAM, "BandAlloc 负行数判坏参数");
    c.Status(XmSparse_BandAlloc(&b, 4, -1, 1, 1), XM_BAD_PARAM, "BandAlloc 负列数判坏参数");
    c.Status(XmSparse_BandAlloc(&b, 4, 4, -1, 1), XM_BAD_PARAM, "BandAlloc 负下带半宽判坏参数");
    c.Status(XmSparse_BandAlloc(&b, 4, 4, 1, -1), XM_BAD_PARAM, "BandAlloc 负上带半宽判坏参数");
    c.Check(b.data == nullptr, "分配失败不留半初始化结构（data 仍为 NULL）");
    c.Check(b.dataOwned == 0, "分配失败不留半初始化结构（dataOwned 仍为 0）");

    c.Status(XmSparse_BandAlloc(&b, 5, 5, 1, 1), XM_OK, "BandAlloc 成功");
    c.Check(b.structSize == sizeof(XmSparseBand), "structSize 回填为 sizeof(XmSparseBand)");
    c.Check(b.rows == 5, "行数回填");
    c.Check(b.cols == 5, "列数回填");
    c.Check(b.lower == 1, "下带半宽回填");
    c.Check(b.upper == 1, "上带半宽回填");
    c.Check(b.data != nullptr, "带缓冲已分配");
    c.Check(b.dataOwned == 1, "带缓冲标记为本层拥有");
    c.Status(XmSparse_ValidateBand(&b), XM_OK, "分配出的带状结构通过校验");

    XmSparse_BandFree(&b);
    c.Check(b.data == nullptr, "释放后 data 置 NULL");
    c.Check(b.dataOwned == 0, "释放后 dataOwned 置 0");
    XmSparse_BandFree(&b);        // 幂等：重复释放安全
    XmSparse_BandFree(nullptr);   // 空指针安全
    c.Check(b.data == nullptr, "重复释放后 data 仍为 NULL（幂等）");
    c.Check(b.dataOwned == 0, "重复释放后 dataOwned 仍为 0（幂等）");

    XmSparseBand empty = {};
    c.Status(XmSparse_BandAlloc(&empty, 0, 0, 0, 0), XM_OK, "0×0 带状分配成功");
    c.Check(empty.data == nullptr, "0×0 带状无缓冲（可寻址长度为 0）");
    c.Status(XmSparse_ValidateBand(&empty), XM_OK, "0×0 带状结构通过校验");
    XmSparse_BandFree(&empty);
}

/* ── ② 带状：`ld` 契约 ─────────────────────────────────────────────────────*/

void RunBandLdContract(xmt::Case& c)
{
    struct LdCase {
        int64_t rows;
        int64_t cols;
        int64_t lower;
        int64_t upper;
        int64_t expect;
    };
    const LdCase cases[4] = {
        {5, 5, 1, 1, 5},    // cols(5) > lower+upper+1(3)
        {3, 10, 2, 2, 10},  // 列数更大
        {10, 3, 2, 2, 5},   // 带宽更大（矩形：行多列少）
        {4, 4, 0, 0, 4},    // 纯对角带
    };
    for (int k = 0; k < 4; ++k) {
        const LdCase& lc = cases[k];
        XmSparseBand b = {};
        c.Status(XmSparse_BandAlloc(&b, lc.rows, lc.cols, lc.lower, lc.upper), XM_OK,
                 "带状分配成功（ld 契约用例）");
        c.Check(b.ld == lc.expect, "ld == max(cols, lower + upper + 1)");
        c.Status(XmSparse_ValidateBand(&b), XM_OK, "分配出的结构满足 ld 契约");
        XmSparse_BandFree(&b);
    }

    // 手工构造 **ld 过小** 的结构（不靠改库）⇒ 校验判坏参数
    {
        double buf[64];
        std::memset(buf, 0, sizeof buf);
        XmSparseBand bad = {};
        bad.structSize = sizeof(XmSparseBand);
        bad.rows       = 4;
        bad.cols       = 4;
        bad.lower      = 1;
        bad.upper      = 1;
        bad.ld         = 2;   // < max(4, 3) ⇒ 不足
        bad.data       = buf;
        bad.dataOwned  = 0;
        c.Status(XmSparse_ValidateBand(&bad), XM_BAD_PARAM, "ld 不足判坏参数");
        c.Check(bad.ld == 2, "校验失败不改写结构（ld 保持调用方原值）");
    }
    // 手工构造 **ld 恰好等于契约下界** 的结构 ⇒ 通过
    {
        double buf[64];
        std::memset(buf, 0, sizeof buf);
        XmSparseBand ok = {};
        ok.structSize = sizeof(XmSparseBand);
        ok.rows       = 4;
        ok.cols       = 4;
        ok.lower      = 1;
        ok.upper      = 1;
        ok.ld         = 4;   // == max(4, 3)
        ok.data       = buf;
        ok.dataOwned  = 0;
        c.Status(XmSparse_ValidateBand(&ok), XM_OK, "ld 恰好等于契约下界时通过校验");
    }
    // 手工构造 **ld 不足** 的结构 ⇒ 逐元素读写同样判坏参数（不越界读）
    {
        double buf[64];
        std::memset(buf, 0, sizeof buf);
        XmSparseBand bad = {};
        bad.structSize = sizeof(XmSparseBand);
        bad.rows       = 4;
        bad.cols       = 4;
        bad.lower      = 1;
        bad.upper      = 1;
        bad.ld         = 2;
        bad.data       = buf;
        bad.dataOwned  = 0;
        double v = 0.0;
        c.Status(XmSparse_BandGet(&bad, 0, 0, &v), XM_BAD_PARAM, "ld 不足的结构读元素判坏参数");
        c.Status(XmSparse_BandSet(&bad, 0, 0, 1.0), XM_BAD_PARAM, "ld 不足的结构写元素判坏参数");
    }
}

/* ── ③ 带状：读写语义 ─────────────────────────────────────────────────────*/

void RunBandReadWrite(xmt::Case& c)
{
    XmSparseBand b = {};
    c.Status(XmSparse_BandAlloc(&b, 5, 5, 1, 1), XM_OK, "带状分配成功（读写用例）");

    // 带内元素往返（主对角线 + 两条邻对角线）
    const int64_t  rI[5] = {0, 1, 2, 3, 4};
    const int64_t  rJ[5] = {0, 1, 2, 3, 4};
    const double   rV[5] = {0.5, -1.5, 2.5, -3.5, 4.5};
    for (int k = 0; k < 5; ++k) {
        c.Status(XmSparse_BandSet(&b, rI[k], rJ[k], rV[k]), XM_OK, "带内元素写入成功");
    }
    for (int k = 0; k < 5; ++k) {
        double v = 0.0;
        c.Status(XmSparse_BandGet(&b, rI[k], rJ[k], &v), XM_OK, "带内元素读取成功");
        c.Near("带内元素往返一致", v, rV[k], 0.0, kTolExact);
    }
    // 上带 / 下带元素同样可写可读
    {
        double v = 0.0;
        c.Status(XmSparse_BandSet(&b, 3, 2, 7.5), XM_OK, "下带元素写入成功");
        c.Status(XmSparse_BandGet(&b, 3, 2, &v), XM_OK, "下带元素读取成功");
        c.Near("下带元素往返一致", v, 7.5, 0.0, kTolExact);
        c.Status(XmSparse_BandSet(&b, 2, 3, -8.5), XM_OK, "上带元素写入成功");
        c.Status(XmSparse_BandGet(&b, 2, 3, &v), XM_OK, "上带元素读取成功");
        c.Near("上带元素往返一致", v, -8.5, 0.0, kTolExact);
    }

    // 带外元素：读出 0 且 XM_OK
    {
        double v = 12345.0;
        c.Status(XmSparse_BandGet(&b, 0, 2, &v), XM_OK, "带外元素读取返回 XM_OK");
        c.Near("带外元素读出结构性零", v, 0.0, 0.0, kTolExact);
    }

    // 带外元素：写入判坏参数，且**带缓冲逐字节不变**
    {
        const size_t bytes = static_cast<size_t>(((b.lower + b.upper + 1) * b.ld) * 8);
        std::vector<unsigned char> snap(bytes);
        std::memcpy(snap.data(), b.data, bytes);
        c.Status(XmSparse_BandSet(&b, 0, 2, 9.5), XM_BAD_PARAM, "带外元素写入判坏参数");
        c.Check(std::memcmp(snap.data(), b.data, bytes) == 0, "带外写入失败后带缓冲逐字节不变");
        c.Status(XmSparse_BandSet(&b, 4, 0, 9.5), XM_BAD_PARAM, "带外元素写入（下带外）判坏参数");
        c.Check(std::memcmp(snap.data(), b.data, bytes) == 0, "带外写入失败后带缓冲仍逐字节不变");
    }

    // 索引越界：Get / Set 判坏参数，且**不写出参**（字节级守值）
    {
        double sentinel = 0.0;
        FillSentinelDouble(&sentinel);
        double v = 0.0;
        FillSentinelDouble(&v);

        c.Status(XmSparse_BandGet(&b, -1, 0, &v), XM_BAD_PARAM, "行下标越界判坏参数");
        c.Check(SameBits(v, sentinel), "行下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BandGet(&b, 5, 0, &v), XM_BAD_PARAM, "行下标越界（上界）判坏参数");
        c.Check(SameBits(v, sentinel), "行下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BandGet(&b, 0, -1, &v), XM_BAD_PARAM, "列下标越界判坏参数");
        c.Check(SameBits(v, sentinel), "列下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BandGet(&b, 0, 5, &v), XM_BAD_PARAM, "列下标越界（上界）判坏参数");
        c.Check(SameBits(v, sentinel), "列下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BandGet(&b, 0, 0, nullptr), XM_BAD_PARAM, "空出参判坏参数");

        const size_t bytes = static_cast<size_t>(((b.lower + b.upper + 1) * b.ld) * 8);
        std::vector<unsigned char> snap(bytes);
        std::memcpy(snap.data(), b.data, bytes);
        c.Status(XmSparse_BandSet(&b, -1, 0, 1.0), XM_BAD_PARAM, "越界写入判坏参数");
        c.Status(XmSparse_BandSet(&b, 5, 0, 1.0), XM_BAD_PARAM, "越界写入（上界）判坏参数");
        c.Status(XmSparse_BandSet(&b, 0, -1, 1.0), XM_BAD_PARAM, "越界写入（列）判坏参数");
        c.Status(XmSparse_BandSet(&b, 0, 5, 1.0), XM_BAD_PARAM, "越界写入（列上界）判坏参数");
        c.Check(std::memcmp(snap.data(), b.data, bytes) == 0, "越界写入失败后带缓冲逐字节不变");
    }

    // NaN 判坏参数；±Inf 允许
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();
        double v = 0.0;
        c.Status(XmSparse_BandGet(&b, 2, 2, &v), XM_OK, "读取既有对角线元素成功");
        c.Near("写入前的对角线元素值", v, 2.5, 0.0, kTolExact);
        c.Status(XmSparse_BandSet(&b, 2, 2, nan), XM_BAD_PARAM, "写入 NaN 判坏参数");
        c.Status(XmSparse_BandGet(&b, 2, 2, &v), XM_OK, "NaN 写入失败后仍可读");
        c.Near("NaN 写入失败后原值不变", v, 2.5, 0.0, kTolExact);
        c.Status(XmSparse_BandSet(&b, 2, 2, inf), XM_OK, "写入 +Inf 允许");
        c.Status(XmSparse_BandGet(&b, 2, 2, &v), XM_OK, "读取 +Inf 成功");
        c.Check(Xm_IsInf(v) && (v > 0.0), "+Inf 读回一致（±Inf 允许）");
        c.Status(XmSparse_BandSet(&b, 2, 2, -inf), XM_OK, "写入 -Inf 允许");
        c.Status(XmSparse_BandGet(&b, 2, 2, &v), XM_OK, "读取 -Inf 成功");
        c.Check(Xm_IsInf(v) && (v < 0.0), "-Inf 读回一致（±Inf 允许）");
        c.Status(XmSparse_ValidateBand(&b), XM_OK, "带内含 ±Inf 不判错（校验通过）");
    }
    XmSparse_BandFree(&b);
}

/* ── ④ 带状：结构校验 ─────────────────────────────────────────────────────*/

void RunBandValidate(xmt::Case& c)
{
    double buf[64];
    std::memset(buf, 0, sizeof buf);

    c.Status(XmSparse_ValidateBand(nullptr), XM_BAD_PARAM, "空指针判坏参数");

    XmSparseBand bad = {};
    bad.structSize = sizeof(XmSparseBand) + 1;
    bad.rows       = 4;
    bad.cols       = 4;
    bad.lower      = 1;
    bad.upper      = 1;
    bad.ld         = 4;
    bad.data       = buf;
    c.Status(XmSparse_ValidateBand(&bad), XM_BAD_PARAM, "structSize 不匹配判坏参数");

    XmSparseBand neg = {};
    neg.structSize = sizeof(XmSparseBand);
    neg.rows       = -1;
    neg.cols       = 4;
    neg.lower      = 1;
    neg.upper      = 1;
    neg.ld         = 4;
    neg.data       = buf;
    c.Status(XmSparse_ValidateBand(&neg), XM_BAD_PARAM, "负行数判坏参数");

    XmSparseBand negc = neg;
    negc.rows = 4;
    negc.cols = -1;
    c.Status(XmSparse_ValidateBand(&negc), XM_BAD_PARAM, "负列数判坏参数");

    XmSparseBand negl = neg;
    negl.cols  = 4;
    negl.lower = -1;
    c.Status(XmSparse_ValidateBand(&negl), XM_BAD_PARAM, "负下带半宽判坏参数");

    XmSparseBand negu = neg;
    negu.cols  = 4;
    negu.lower = 1;
    negu.upper = -1;
    c.Status(XmSparse_ValidateBand(&negu), XM_BAD_PARAM, "负上带半宽判坏参数");

    XmSparseBand nodata = {};
    nodata.structSize = sizeof(XmSparseBand);
    nodata.rows       = 4;
    nodata.cols       = 4;
    nodata.lower      = 1;
    nodata.upper      = 1;
    nodata.ld         = 4;
    nodata.data       = nullptr;
    c.Status(XmSparse_ValidateBand(&nodata), XM_BAD_PARAM, "有元素却无缓冲判坏参数");

    XmSparseBand extradata = {};
    extradata.structSize = sizeof(XmSparseBand);
    extradata.rows       = 0;
    extradata.cols       = 0;
    extradata.lower      = 0;
    extradata.upper      = 0;
    extradata.ld         = 1;
    extradata.data       = buf;
    c.Status(XmSparse_ValidateBand(&extradata), XM_BAD_PARAM, "无元素却带缓冲判坏参数");

    XmSparseBand nanb = {};
    nanb.structSize = sizeof(XmSparseBand);
    nanb.rows       = 4;
    nanb.cols       = 4;
    nanb.lower      = 1;
    nanb.upper      = 1;
    nanb.ld         = 4;
    nanb.data       = buf;
    std::memset(buf, 0, sizeof buf);
    buf[3] = std::numeric_limits<double>::quiet_NaN();
    c.Status(XmSparse_ValidateBand(&nanb), XM_BAD_PARAM, "带内含 NaN 判坏参数");

    std::memset(buf, 0, sizeof buf);
    buf[0] = std::numeric_limits<double>::infinity();
    buf[1] = -std::numeric_limits<double>::infinity();
    c.Status(XmSparse_ValidateBand(&nanb), XM_OK, "带内含 ±Inf 不判错");
}

/* ── ⑤ 带状：异路参照对账 ─────────────────────────────────────────────────*/

void RunBandReference(xmt::Case& c)
{
    // 手写三元组（逻辑坐标；**精确可表示的半整数**）
    const int64_t rows  = 6;
    const int64_t cols  = 6;
    const int64_t lower = 2;
    const int64_t upper = 1;
    const int64_t ri[8] = {0, 1, 2, 3, 4, 5, 2, 4};
    const int64_t ci[8] = {0, 0, 1, 1, 3, 3, 0, 4};
    const double  vv[8] = {1.5, -2.5, 3.5, -4.5, 5.5, -6.5, 0.25, -0.75};

    const RefDense dense = RefDenseFromTriples(rows, cols, ri, ci, vv, 8);

    XmSparseBand b = {};
    c.Status(XmSparse_BandAlloc(&b, rows, cols, lower, upper), XM_OK, "参照用例：带状分配成功");
    for (int k = 0; k < 8; ++k) {
        c.Status(XmSparse_BandSet(&b, ri[k], ci[k], vv[k]), XM_OK, "参照用例：写入手写三元组");
    }
    c.Status(XmSparse_ValidateBand(&b), XM_OK, "参照用例：结构校验通过");

    // 逐元素与稠密参照比对（**逐位**）
    bool allSame = true;
    bool sawOutOfBand = false;
    for (int64_t i = 0; i < rows; ++i) {
        for (int64_t j = 0; j < cols; ++j) {
            double got = 0.0;
            if (!XM_SUCCEEDED(XmSparse_BandGet(&b, i, j, &got))) {
                allSame = false;
                break;
            }
            if (!SameBits(got, dense.At(i, j))) {
                allSame = false;
                break;
            }
            if (!RefInBand(i, j, lower, upper)) {
                sawOutOfBand = true;
                if (!SameBits(got, 0.0)) {
                    allSame = false;
                    break;
                }
            }
        }
    }
    c.Check(allSame, "逐元素与稠密参照一致（异路参照：稠密数组 vs 对角线寻址）");
    c.Check(sawOutOfBand, "参照用例确实覆盖了带外元素（判据有区分力）");
    XmSparse_BandFree(&b);
}

/* ── ⑥ 块稀疏：分配 / 释放 ───────────────────────────────────────────────*/

void RunBsrAllocFree(xmt::Case& c)
{
    XmSparseBsr b = {};
    c.Status(XmSparse_BsrAlloc(nullptr, 2, 2, 4, 4, 2, XM_INDEX_I64), XM_BAD_PARAM,
             "BsrAlloc 空出参判坏参数");
    c.Status(XmSparse_BsrAlloc(&b, 0, 2, 4, 4, 2, XM_INDEX_I64), XM_BAD_PARAM,
             "块行高非正判坏参数");
    c.Status(XmSparse_BsrAlloc(&b, 2, 0, 4, 4, 2, XM_INDEX_I64), XM_BAD_PARAM,
             "块列宽非正判坏参数");
    c.Status(XmSparse_BsrAlloc(&b, 2, 2, -1, 4, 2, XM_INDEX_I64), XM_BAD_PARAM,
             "负逻辑行数判坏参数");
    c.Status(XmSparse_BsrAlloc(&b, 2, 2, 4, -1, 2, XM_INDEX_I64), XM_BAD_PARAM,
             "负逻辑列数判坏参数");
    c.Status(XmSparse_BsrAlloc(&b, 2, 2, 4, 4, -1, XM_INDEX_I64), XM_BAD_PARAM,
             "负容量判坏参数");
    c.Check(b.rowPtr.data == nullptr, "分配失败不留半初始化结构（块行指针为 NULL）");
    c.Check(b.colIdx.data == nullptr, "分配失败不留半初始化结构（块列索引为 NULL）");
    c.Check(b.blockValues == nullptr, "分配失败不留半初始化结构（块缓冲为 NULL）");
    c.Check(b.nnzBlocks == 0, "分配失败不留半初始化结构（块数为 0）");

    c.Status(XmSparse_BsrAlloc(&b, 2, 2, 5, 5, 3, XM_INDEX_I64), XM_OK, "BsrAlloc 成功");
    c.Check(b.structSize == sizeof(XmSparseBsr), "structSize 回填为 sizeof(XmSparseBsr)");
    c.Check(b.blockRows == 2, "块行高回填");
    c.Check(b.blockCols == 2, "块列宽回填");
    c.Check(b.logicalRows == 5, "逻辑行数回填");
    c.Check(b.logicalCols == 5, "逻辑列数回填");
    c.Check(b.nnzBlocks == 3, "nnzBlocks == 容量（容量语义，不是实数）");
    c.Check(b.rowPtr.count == 4, "块行指针长度 = 块行数 + 1（ceil(5/2) = 3）");
    c.Check(b.colIdx.count == 3, "块列索引长度 = 容量");
    c.Check(b.blockValues != nullptr, "块缓冲已分配");
    c.Check(b.blockValuesOwned == 1, "块缓冲标记为本层拥有");

    XmSparse_BsrFree(&b);
    c.Check(b.blockValues == nullptr, "释放后块缓冲置 NULL");
    c.Check(b.blockValuesOwned == 0, "释放后块缓冲标记清零");
    c.Check(b.rowPtr.data == nullptr, "释放后块行指针置 NULL");
    c.Check(b.rowPtr.count == 0, "释放后块行指针计数清零");
    c.Check(b.colIdx.data == nullptr, "释放后块列索引置 NULL");
    XmSparse_BsrFree(&b);        // 幂等：重复释放安全
    XmSparse_BsrFree(nullptr);   // 空指针安全
    c.Check(b.blockValues == nullptr, "重复释放后块缓冲仍为 NULL（幂等）");
    c.Check(b.rowPtr.count == 0, "重复释放后块行指针计数仍为 0（幂等）");
}

/* ── ⑦ 块稀疏：块定位 / 块内布局 / 尾部残块 ───────────────────────────────*/

void RunBsrLayout(xmt::Case& c)
{
    // 块行数 / 块列数的向上取整
    {
        XmSparseBsr b = {};
        c.Status(XmSparse_BsrAlloc(&b, 2, 3, 5, 5, 1, XM_INDEX_I64), XM_OK, "块稀疏分配成功");
        c.Check(b.rowPtr.count == 4, "块行数 = ceil(5/2) = 3 ⇒ 块行指针长度 4");
        XmSparse_BsrFree(&b);
    }
    {
        XmSparseBsr b = {};
        c.Status(XmSparse_BsrAlloc(&b, 2, 2, 4, 5, 1, XM_INDEX_I64), XM_OK, "块稀疏分配成功");
        c.Check(b.rowPtr.count == 3, "块行数 = ceil(4/2) = 2 ⇒ 块行指针长度 3");
        XmSparse_BsrFree(&b);
    }
    {
        XmSparseBsr b = {};
        c.Status(XmSparse_BsrAlloc(&b, 2, 2, 0, 0, 0, XM_INDEX_I64), XM_OK, "0×0 块稀疏分配成功");
        c.Check(b.rowPtr.count == 1, "块行数 = 0 ⇒ 块行指针长度 1");
        c.Check(b.blockValues == nullptr, "0×0 块稀疏无块缓冲");
        XmSparse_BsrFree(&b);
    }

    // 块内布局：`li * blockCols + lj`（2×2 块 ⇒ 偏移 0/1/2/3）
    {
        BsrBuilder bb;
        c.Status(bb.Begin(2, 2, 4, 4, 4), XM_OK, "块稀疏分配成功（块内布局用例）");
        c.Status(bb.AddBlock(0, 0), XM_OK, "登记块 (0,0)");
        c.Status(bb.Finish(), XM_OK, "块级索引装配完成");
        bb.SetLocal(0, 1, 1, 7.5);
        c.Check(SameBits(bb.b.blockValues[3], 7.5), "块内偏移 = li * blockCols + lj（(1,1) ⇒ 3）");
        double v = 0.0;
        c.Status(XmSparse_BsrGet(&bb.b, 1, 1, &v), XM_OK, "读取块内元素成功");
        c.Near("块内元素解码与编码一致", v, 7.5, 0.0, kTolExact);
        bb.SetLocal(0, 0, 1, -2.5);
        c.Check(SameBits(bb.b.blockValues[1], -2.5), "块内偏移 (0,1) ⇒ 1");
        c.Status(XmSparse_BsrGet(&bb.b, 0, 1, &v), XM_OK, "读取块内元素成功");
        c.Near("块内元素解码与编码一致", v, -2.5, 0.0, kTolExact);
        bb.Release();
    }

    // 尾部残块：按**完整**块尺寸分配，填充部分恒 0
    {
        BsrBuilder bb;
        c.Status(bb.Begin(2, 2, 5, 5, 4), XM_OK, "块稀疏分配成功（尾部残块用例）");
        c.Status(bb.AddBlock(2, 0), XM_OK, "登记尾部残块 (2,0)");
        c.Status(bb.Finish(), XM_OK, "块级索引装配完成");
        c.Check(SameBits(bb.b.blockValues[0], 0.0), "尾部残块的填充元素 (0,0) 恒为 0");
        c.Check(SameBits(bb.b.blockValues[1], 0.0), "尾部残块的填充元素 (0,1) 恒为 0");
        c.Check(SameBits(bb.b.blockValues[2], 0.0), "尾部残块的填充元素 (1,0) 恒为 0");
        c.Check(SameBits(bb.b.blockValues[3], 0.0), "尾部残块的填充元素 (1,1) 恒为 0");
        // 写尾部残块的**有效**部分（第 4 行），填充部分仍须为 0
        c.Status(XmSparse_BsrSet(&bb.b, 4, 0, 6.5), XM_OK, "尾部残块的有效元素写入成功");
        c.Check(SameBits(bb.b.blockValues[0], 6.5), "尾部残块的有效元素落在局部 (0,0)");
        c.Check(SameBits(bb.b.blockValues[2], 0.0), "写入后尾部残块的填充元素仍为 0");
        // 填充部分**不构成矩阵元素**：逻辑行 5 不存在
        double v = 0.0;
        c.Status(XmSparse_BsrGet(&bb.b, 5, 0, &v), XM_BAD_PARAM, "填充部分不是矩阵元素（行越界）");
        bb.Release();
    }
}

/* ── ⑧ 块稀疏：读写语义 ───────────────────────────────────────────────────*/

void RunBsrReadWrite(xmt::Case& c)
{
    BsrBuilder bb;
    c.Status(bb.Begin(2, 2, 4, 4, 4), XM_OK, "块稀疏分配成功（读写用例）");
    c.Status(bb.AddBlock(0, 0), XM_OK, "登记块 (0,0)");
    c.Status(bb.AddBlock(1, 1), XM_OK, "登记块 (1,1)");
    c.Status(bb.Finish(), XM_OK, "块级索引装配完成");
    c.Check(bb.b.nnzBlocks == 2, "实际块数 = 2");
    c.Status(XmSparse_ValidateBsr(&bb.b), XM_OK, "手工装配的结构通过校验");

    // 块内元素往返
    c.Status(XmSparse_BsrSet(&bb.b, 0, 0, 1.5), XM_OK, "块内元素写入成功");
    c.Status(XmSparse_BsrSet(&bb.b, 1, 1, -2.5), XM_OK, "块内元素写入成功");
    c.Status(XmSparse_BsrSet(&bb.b, 2, 2, 3.5), XM_OK, "块内元素写入成功");
    c.Status(XmSparse_BsrSet(&bb.b, 3, 3, -4.5), XM_OK, "块内元素写入成功");
    {
        double v = 0.0;
        c.Status(XmSparse_BsrGet(&bb.b, 0, 0, &v), XM_OK, "块内元素读取成功");
        c.Near("块 (0,0) 的 (0,0) 往返一致", v, 1.5, 0.0, kTolExact);
        c.Status(XmSparse_BsrGet(&bb.b, 1, 1, &v), XM_OK, "块内元素读取成功");
        c.Near("块 (0,0) 的 (1,1) 往返一致", v, -2.5, 0.0, kTolExact);
        c.Status(XmSparse_BsrGet(&bb.b, 2, 2, &v), XM_OK, "块内元素读取成功");
        c.Near("块 (1,1) 的 (0,0) 往返一致", v, 3.5, 0.0, kTolExact);
        c.Status(XmSparse_BsrGet(&bb.b, 3, 3, &v), XM_OK, "块内元素读取成功");
        c.Near("块 (1,1) 的 (1,1) 往返一致", v, -4.5, 0.0, kTolExact);
    }

    // 块不存在：读出 0 且 XM_OK；写入判坏参数且**已有块数据不变**
    {
        double v = 999.0;
        c.Status(XmSparse_BsrGet(&bb.b, 0, 2, &v), XM_OK, "块不存在时读取返回 XM_OK");
        c.Near("块不存在读出结构性零", v, 0.0, 0.0, kTolExact);
        c.Status(XmSparse_BsrGet(&bb.b, 2, 0, &v), XM_OK, "块不存在时读取返回 XM_OK");
        c.Near("块不存在读出结构性零", v, 0.0, 0.0, kTolExact);

        const size_t bytes = static_cast<size_t>((bb.used * bb.perBlock) * 8);
        std::vector<unsigned char> snap(bytes);
        std::memcpy(snap.data(), bb.b.blockValues, bytes);
        c.Status(XmSparse_BsrSet(&bb.b, 0, 2, 9.5), XM_BAD_PARAM, "块不存在时写入判坏参数");
        c.Status(XmSparse_BsrSet(&bb.b, 2, 0, 9.5), XM_BAD_PARAM, "块不存在时写入判坏参数");
        c.Check(std::memcmp(snap.data(), bb.b.blockValues, bytes) == 0,
                "块不存在写入失败后已有块数据逐字节不变");
    }

    // 索引越界：Get / Set 判坏参数，且**不写出参**（字节级守值）
    {
        double sentinel = 0.0;
        FillSentinelDouble(&sentinel);
        double v = 0.0;
        FillSentinelDouble(&v);
        c.Status(XmSparse_BsrGet(&bb.b, -1, 0, &v), XM_BAD_PARAM, "行下标越界判坏参数");
        c.Check(SameBits(v, sentinel), "行下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BsrGet(&bb.b, 4, 0, &v), XM_BAD_PARAM, "行下标越界（上界）判坏参数");
        c.Check(SameBits(v, sentinel), "行下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BsrGet(&bb.b, 0, -1, &v), XM_BAD_PARAM, "列下标越界判坏参数");
        c.Check(SameBits(v, sentinel), "列下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BsrGet(&bb.b, 0, 4, &v), XM_BAD_PARAM, "列下标越界（上界）判坏参数");
        c.Check(SameBits(v, sentinel), "列下标越界时不写出参（字节级守值）");
        c.Status(XmSparse_BsrGet(&bb.b, 0, 0, nullptr), XM_BAD_PARAM, "空出参判坏参数");

        const size_t bytes = static_cast<size_t>((bb.used * bb.perBlock) * 8);
        std::vector<unsigned char> snap(bytes);
        std::memcpy(snap.data(), bb.b.blockValues, bytes);
        c.Status(XmSparse_BsrSet(&bb.b, -1, 0, 1.0), XM_BAD_PARAM, "越界写入判坏参数");
        c.Status(XmSparse_BsrSet(&bb.b, 4, 0, 1.0), XM_BAD_PARAM, "越界写入（上界）判坏参数");
        c.Status(XmSparse_BsrSet(&bb.b, 0, -1, 1.0), XM_BAD_PARAM, "越界写入（列）判坏参数");
        c.Status(XmSparse_BsrSet(&bb.b, 0, 4, 1.0), XM_BAD_PARAM, "越界写入（列上界）判坏参数");
        c.Check(std::memcmp(snap.data(), bb.b.blockValues, bytes) == 0,
                "越界写入失败后已有块数据逐字节不变");
    }

    // NaN 判坏参数；±Inf 允许
    {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();
        double v = 0.0;
        c.Status(XmSparse_BsrGet(&bb.b, 0, 0, &v), XM_OK, "读取既有块内元素成功");
        c.Near("写入前的块内元素值", v, 1.5, 0.0, kTolExact);
        c.Status(XmSparse_BsrSet(&bb.b, 0, 0, nan), XM_BAD_PARAM, "写入 NaN 判坏参数");
        c.Status(XmSparse_BsrGet(&bb.b, 0, 0, &v), XM_OK, "NaN 写入失败后仍可读");
        c.Near("NaN 写入失败后原值不变", v, 1.5, 0.0, kTolExact);
        c.Status(XmSparse_BsrSet(&bb.b, 0, 0, inf), XM_OK, "写入 +Inf 允许");
        c.Status(XmSparse_BsrGet(&bb.b, 0, 0, &v), XM_OK, "读取 +Inf 成功");
        c.Check(Xm_IsInf(v) && (v > 0.0), "+Inf 读回一致（±Inf 允许）");
        c.Status(XmSparse_BsrSet(&bb.b, 0, 0, -inf), XM_OK, "写入 -Inf 允许");
        c.Status(XmSparse_BsrGet(&bb.b, 0, 0, &v), XM_OK, "读取 -Inf 成功");
        c.Check(Xm_IsInf(v) && (v < 0.0), "-Inf 读回一致（±Inf 允许）");
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_OK, "块内含 ±Inf 不判错（校验通过）");
    }
    bb.Release();
}

/* ── ⑨ 块稀疏：结构校验的负路径 ───────────────────────────────────────────*/

void RunBsrValidate(xmt::Case& c)
{
    // 造一个**合法**的 2×2 块 / 4×4 逻辑的结构作为负路径的基线
    BsrBuilder bb;
    c.Status(bb.Begin(2, 2, 4, 4, 4), XM_OK, "块稀疏分配成功（校验负路径用例）");
    c.Status(bb.AddBlock(0, 0), XM_OK, "登记块 (0,0)");
    c.Status(bb.AddBlock(1, 1), XM_OK, "登记块 (1,1)");
    c.Status(bb.Finish(), XM_OK, "块级索引装配完成");
    c.Status(XmSparse_ValidateBsr(&bb.b), XM_OK, "基线结构通过校验");

    int64_t* rp = static_cast<int64_t*>(bb.b.rowPtr.data);
    int64_t* ci = static_cast<int64_t*>(bb.b.colIdx.data);

    // ① structSize 不匹配
    {
        XmSparseBsr bad = bb.b;
        bad.structSize = sizeof(XmSparseBsr) + 1;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "structSize 不匹配判坏参数");
    }
    // ② 块行指针长度错
    {
        XmSparseBsr bad = bb.b;
        bad.rowPtr.count = 2;   // 应为块行数 + 1 = 3
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "块行指针长度错判坏参数");
    }
    // ③ 块行指针首项非 0
    {
        rp[0] = 1;
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_BAD_PARAM, "块行指针首项非 0 判坏参数");
        rp[0] = 0;
    }
    // ④ 块行指针非单调
    {
        rp[1] = 2;
        rp[2] = 1;   // 末项 < 前项 ⇒ 非单调
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_BAD_PARAM, "块行指针非单调判坏参数");
        rp[1] = 1;
        rp[2] = 2;
    }
    // ⑤ 块行指针末项 ≠ 块数
    {
        rp[2] = 3;   // 实际块数是 2
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_BAD_PARAM, "块行指针末项不等于块数判坏参数");
        rp[2] = 2;
    }
    // ⑥ 块列索引越界（块列数 = ceil(4/2) = 2 ⇒ 合法值是 0 / 1）
    {
        ci[0] = 2;
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_BAD_PARAM, "块列索引越界判坏参数");
        ci[0] = 0;
    }
    // ⑦ 同一块行内块列索引非严格升序
    {
        rp[1] = 2;   // 块行 0 含两个块（列索引 0 与 0 ⇒ 非严格升序）
        ci[0] = 0;
        ci[1] = 0;
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_BAD_PARAM, "块行内列索引非严格升序判坏参数");
        rp[1] = 1;
        ci[1] = 1;
    }
    // ⑧ 块值缓冲与块数不匹配
    {
        XmSparseBsr bad = bb.b;
        bad.blockValues = nullptr;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "有块却无块缓冲判坏参数");
        XmSparseBsr bad2 = bb.b;
        bad2.nnzBlocks = 0;
        c.Status(XmSparse_ValidateBsr(&bad2), XM_BAD_PARAM, "无块却带块缓冲判坏参数");
    }
    // ⑨ 块数据含 NaN
    {
        bb.b.blockValues[1] = std::numeric_limits<double>::quiet_NaN();
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_BAD_PARAM, "块数据含 NaN 判坏参数");
        bb.b.blockValues[1] = 0.0;
    }
    // ⑩ ±Inf 允许
    {
        bb.b.blockValues[0] = std::numeric_limits<double>::infinity();
        bb.b.blockValues[1] = -std::numeric_limits<double>::infinity();
        c.Status(XmSparse_ValidateBsr(&bb.b), XM_OK, "块数据含 ±Inf 不判错");
        bb.b.blockValues[0] = 0.0;
        bb.b.blockValues[1] = 0.0;
    }
    // ⑪ 块尺寸 / 维度非法
    {
        XmSparseBsr bad = bb.b;
        bad.blockRows = 0;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "块行高非正判坏参数");
        bad.blockRows = 2;
        bad.blockCols = 0;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "块列宽非正判坏参数");
        bad.blockCols = 2;
        bad.logicalRows = -1;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "负逻辑行数判坏参数");
        bad.logicalRows = 4;
        bad.logicalCols = -1;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "负逻辑列数判坏参数");
        bad.logicalCols = 4;
        bad.nnzBlocks = -1;
        c.Status(XmSparse_ValidateBsr(&bad), XM_BAD_PARAM, "负块数判坏参数");
    }
    // ⑫ I32 留一格：INT32_MAX 越界、INT32_MAX−1 合法
    {
        XmSparseBsr i32 = {};
        const XmStatus st = XmSparse_BsrAlloc(&i32, 1, 1, 1, 3000000000, 1, XM_INDEX_I32);
        c.Status(st, XM_OK, "I32 块稀疏分配成功");
        int32_t* rp32 = static_cast<int32_t*>(i32.rowPtr.data);
        int32_t* ci32 = static_cast<int32_t*>(i32.colIdx.data);
        rp32[0] = 0;
        rp32[1] = 1;
        i32.nnzBlocks = 1;
        ci32[0] = 2147483647;   // INT32_MAX > INT32_MAX−1 ⇒ 越界
        c.Status(XmSparse_ValidateBsr(&i32), XM_BAD_PARAM, "I32 结构里出现 > INT32_MAX−1 的索引判坏参数");
        ci32[0] = 2147483646;   // INT32_MAX−1 = 留一格上界 ⇒ 合法
        c.Status(XmSparse_ValidateBsr(&i32), XM_OK, "I32 留一格上界（INT32_MAX−1）合法");
        XmSparse_BsrFree(&i32);
    }
    c.Status(XmSparse_ValidateBsr(nullptr), XM_BAD_PARAM, "空指针判坏参数");
    bb.Release();
}

/* ── ⑩ 块稀疏：异路参照对账 ───────────────────────────────────────────────*/

void RunBsrReference(xmt::Case& c)
{
    // 手写三元组（**逻辑坐标**；精确可表示的半整数）
    const int64_t logicalRows = 5;
    const int64_t logicalCols = 5;
    const int64_t blockRows = 2;
    const int64_t blockCols = 2;
    const int64_t triI[6] = {0, 1, 2, 3, 4, 2};
    const int64_t triJ[6] = {0, 0, 1, 2, 4, 3};
    const double  triV[6] = {1.5, -2.5, 3.5, -4.5, 5.5, 0.25};

    const RefDense dense = RefDenseFromTriples(logicalRows, logicalCols, triI, triJ, triV, 6);

    // 手工编码：按块网格逐块收集非空块（块号按 (bi,bj) 升序 ⇒ 块行内严格升序）
    BsrBuilder bb;
    c.Status(bb.Begin(blockRows, blockCols, logicalRows, logicalCols, 8), XM_OK,
             "参照用例：块稀疏分配成功");
    std::vector<int64_t> blockBi;
    std::vector<int64_t> blockBj;
    for (int64_t bi = 0; bi < 3; ++bi) {
        for (int64_t bj = 0; bj < 3; ++bj) {
            bool used = false;
            for (int k = 0; k < 6; ++k) {
                int64_t tbi = 0;
                int64_t tbj = 0;
                int64_t tli = 0;
                int64_t tlj = 0;
                RefBlockOf(triI[k], triJ[k], blockRows, blockCols, &tbi, &tbj, &tli, &tlj);
                if ((tbi == bi) && (tbj == bj)) {
                    used = true;
                }
            }
            if (used) {
                blockBi.push_back(bi);
                blockBj.push_back(bj);
            }
        }
    }
    for (size_t k = 0; k < blockBi.size(); ++k) {
        c.Status(bb.AddBlock(blockBi[k], blockBj[k]), XM_OK, "参照用例：登记非空块");
    }
    for (size_t k = 0; k < blockBi.size(); ++k) {
        for (int t = 0; t < 6; ++t) {
            int64_t tbi = 0;
            int64_t tbj = 0;
            int64_t tli = 0;
            int64_t tlj = 0;
            RefBlockOf(triI[t], triJ[t], blockRows, blockCols, &tbi, &tbj, &tli, &tlj);
            if ((tbi == blockBi[k]) && (tbj == blockBj[k])) {
                bb.SetLocal(static_cast<int64_t>(k), tli, tlj, triV[t]);
            }
        }
    }
    c.Status(bb.Finish(), XM_OK, "参照用例：块级索引装配完成");
    c.Check(bb.b.nnzBlocks == 4, "参照用例：非空块数 = 4");
    c.Status(XmSparse_ValidateBsr(&bb.b), XM_OK, "参照用例：结构校验通过");

    // 逐元素与稠密参照比对（**逐位**）
    bool allSame = true;
    bool sawMissingBlock = false;
    for (int64_t i = 0; i < logicalRows; ++i) {
        for (int64_t j = 0; j < logicalCols; ++j) {
            double got = 0.0;
            if (!XM_SUCCEEDED(XmSparse_BsrGet(&bb.b, i, j, &got))) {
                allSame = false;
                break;
            }
            if (!SameBits(got, dense.At(i, j))) {
                allSame = false;
                break;
            }
            int64_t bi = 0;
            int64_t bj = 0;
            int64_t li = 0;
            int64_t lj = 0;
            RefBlockOf(i, j, blockRows, blockCols, &bi, &bj, &li, &lj);
            bool inBlock = false;
            for (size_t k = 0; k < blockBi.size(); ++k) {
                if ((blockBi[k] == bi) && (blockBj[k] == bj)) {
                    inBlock = true;
                }
            }
            if (!inBlock) {
                sawMissingBlock = true;
                if (!SameBits(got, 0.0)) {
                    allSame = false;
                    break;
                }
            }
        }
    }
    c.Check(allSame, "逐元素与稠密参照一致（异路参照：稠密数组 vs 块级寻址）");
    c.Check(sawMissingBlock, "参照用例确实覆盖了块不存在的元素（判据有区分力）");
    bb.Release();
}

/* ── ⑪ 分配失败（注入分配器） ─────────────────────────────────────────────*/

void RunAllocFailure(xmt::Case& c)
{
    AllocPolicy pol = {true, 0};
    {
        AllocGuard guard(pol);

        // ① 带状分配 ⇒ XM_OOM，且**不留半初始化结构**
        XmSparseBand b = {};
        b.structSize = kStructSentinel;
        b.rows       = 123;
        b.ld         = 456;
        c.Status(XmSparse_BandAlloc(&b, 4, 4, 1, 1), XM_OOM, "注入失败分配器 ⇒ BandAlloc 判 OOM");
        c.Check(b.data == nullptr, "带状分配失败后不留半初始化结构（data 仍为 NULL）");
        c.Check(b.dataOwned == 0, "带状分配失败后不留半初始化结构（dataOwned 仍为 0）");
        c.Check(b.structSize == kStructSentinel, "带状分配失败后不改写调用方的结构体");
        c.Check(b.rows == 123, "带状分配失败后不改写调用方的结构体（行数保持原值）");
        c.Check(b.ld == 456, "带状分配失败后不改写调用方的结构体（ld 保持原值）");

        // ② 块稀疏分配 ⇒ XM_OOM，且**不留半初始化结构**
        XmSparseBsr s = {};
        s.structSize = kStructSentinel;
        s.nnzBlocks  = 7;
        s.blockRows  = 3;
        c.Status(XmSparse_BsrAlloc(&s, 2, 2, 4, 4, 2, XM_INDEX_I64), XM_OOM,
                 "注入失败分配器 ⇒ BsrAlloc 判 OOM");
        c.Check(s.rowPtr.data == nullptr, "块稀疏分配失败后不留半初始化结构（行指针为 NULL）");
        c.Check(s.colIdx.data == nullptr, "块稀疏分配失败后不留半初始化结构（列索引为 NULL）");
        c.Check(s.blockValues == nullptr, "块稀疏分配失败后不留半初始化结构（块缓冲为 NULL）");
        c.Check(s.blockValuesOwned == 0, "块稀疏分配失败后不留半初始化结构（块缓冲标记为 0）");
        c.Check(s.structSize == kStructSentinel, "块稀疏分配失败后不改写调用方的结构体");
        c.Check(s.nnzBlocks == 7, "块稀疏分配失败后不改写调用方的结构体（块数保持原值）");
        c.Check(s.blockRows == 3, "块稀疏分配失败后不改写调用方的结构体（块行高保持原值）");

        // ③ **注入生效的对照**：确实会分配的入口在注入下判 OOM
        //    （防止"仍 XM_OK"退化成空断言）
        XmIndexArray arr = {};
        c.Status(XmSparse_IndexArrayAlloc(&arr, 4, XM_INDEX_I64), XM_OOM,
                 "注入生效的对照：确实会分配的入口判 OOM");
        c.Check(arr.data == nullptr, "注入生效的对照：失败后不留半初始化索引数组");
    }
    // ④ 还原后同样的调用成功 ⇒ 上一步的 OOM 是**注入**造成的，不是实现缺陷
    {
        XmSparseBand b = {};
        c.Status(XmSparse_BandAlloc(&b, 4, 4, 1, 1), XM_OK, "还原分配器后 BandAlloc 成功（注入的对照）");
        c.Check(b.data != nullptr, "还原分配器后带缓冲已分配");
        c.Check(b.dataOwned == 1, "还原分配器后带缓冲标记为本层拥有");
        XmSparse_BandFree(&b);

        XmSparseBsr s = {};
        c.Status(XmSparse_BsrAlloc(&s, 2, 2, 4, 4, 2, XM_INDEX_I64), XM_OK,
                 "还原分配器后 BsrAlloc 成功（注入的对照）");
        c.Check(s.blockValues != nullptr, "还原分配器后块缓冲已分配");
        XmSparse_BsrFree(&s);
    }
}

} /* namespace */

/* 入口符号带 C 链接：R7 预登记槽位在 tests/Unit/Main.cpp 里以 `extern "C"` 声明
 * （与本层首批的四个套件的纯 C++ 链接**不同款**）⇒ 定义侧必须同款，否则链接期
 * 找不到符号（2026-10-23 实测：`undefined reference to XmTest_SparseBandBsr_Run`）。 */
extern "C" int XmTest_SparseBandBsr_Run(void)
{
    xmt::Case c;
    c.Check(RefSelfCheck(), "参照侧自校验通过（判据自身可靠）");
    RunBandAllocFree(c);
    RunBandLdContract(c);
    RunBandReadWrite(c);
    RunBandValidate(c);
    RunBandReference(c);
    RunBsrAllocFree(c);
    RunBsrLayout(c);
    RunBsrReadWrite(c);
    RunBsrValidate(c);
    RunBsrReference(c);
    RunAllocFailure(c);
    return c.Report("SparseBandBsr");
}
