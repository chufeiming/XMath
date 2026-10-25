/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestCoreLayout.cpp
 *  模块:   tests/Unit/Core（L0-Core 布局重排原语套件）
 *  职责:   行 ↔ 列主序内存重排原语的逐元素、带隙、负路径与交叉一致性断言
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **位精确必须逐位断言，不能用近似**：本原语只搬运元素、不做算术 ⇒ 目标与
 *      源**逐位相同**。断言用**位模式比较**（整数比较位模式），而不是浮点
 *      `==`（框架禁裸相等断言）或容差断言——容差会把"搬运错了 1 ULP"这种真
 *      缺陷放过去，而位精确搬运一旦错位就一定是**错位**，不是"接近"。
 *
 *      **带隙（lda > cols）是重排里最容易错的一处**：列主序的行填充位必须被
 *      **跳过**（源里读、目标里不写），否则目标缓冲会出现"每隔 cols 个元素
 *      插一个填充"的错位结果。本套件用**填充位写毒值**来证明它真的被跳过。
 *
 *      **失败不写出参逐条验证**（22 篇 §3.1）：负路径用哨兵缓冲检查"目标一个
 *      字节都没被改写"、"误差界一个字段都没被改写"。
 *
 *      **与 L11 路径交叉对账**（15 篇 §1.3 的单一实现点）：L11 的
 *      `XmPlatform_ViewFromColumnMajor()` 与本套件的原语是**两条入口**，
 *      同一份列主序输入必须得到**逐位相同**的结果 ⇒ 两边的下标算术若有分叉
 *      （带隙处理 / 跨度校验），这里会立刻炸出来。
 *
 *      **跨度下界与容量口径必须被机械核对**（26 篇 A-196 的病根）：A-196 抓到
 *      的是「公共头的布局注释撒谎」⇒ 其根因是**这类注释从未被机械核对过**⇒ ⇒
 *      本套件除断言**行为**（`cols <= lda < rows` 区间被拒 / 没有越界读）外，另
 *      **扫描公共头源码文本**、断言跨度下界与容量口径逐字一致 ⇒ ⇒ 承诺面也进断言。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Layout.h、XMath/Core/Precision.h、
 *          XMath/Platform/Interop.h
 *  导出:   XmTest_CoreLayout_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0；
 *          ③ 本套件不写任何共享状态（单线程单元层）
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（W15：L0-Core 布局重排原语套件）
 *      2026-10-25  rev2  **补 `cols <= lda < rows` 区间的负例 + 承诺面机械核对**
 *                      （26 篇 A-198 / A-199，W-N7i）：该区间在旧口径下**合法**
 *                      ⇒ 是 A-198 的**测试盲区** ⇒ 新增：① 区间必须被拒（typed 档与
 *                      字节档各一条）；② **没有发生搬运**（目标缓冲一个字节都没被
 *                      改写、误差界一个字段都没被改写 ⇒ 22 篇 §3.1）；③ 源缓冲
 *                      **恰好**只有实现若不校验就会读到的长度（越界读会被消毒器
 *                      抓到）；④ 下界下方一格 `lda == rows - 1` 同样被拒；
 *                      ⑤ 边界 `lda == rows` 必须被接受且逐位正确；⑥ **扫描公共头
 *                      源码文本**断言跨度下界与容量口径逐字一致（A-196 病根的正面
 *                      封堵）；⇒ 既有负例「`lda` 不小于 `cols`」按新口径改写
 *============================================================================*/

#include "XMath/Core/Layout.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Platform/Interop.h"

#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>

#include "Framework/Case.h"

namespace {

/// 哨兵字节（用于验证"失败不写出参"）
constexpr uint8_t kSentinel = 0xA5;

/// 读文件全部内容（源码扫描用）
bool ReadWholeFile(const char* path, std::string* out)
{
    std::FILE* fp = std::fopen(path, "rb");
    if (fp == nullptr) {
        return false;
    }
    out->clear();
    char buf[4096];
    size_t n = 0U;
    while ((n = std::fread(buf, 1U, sizeof buf, fp)) > 0U) {
        out->append(buf, n);
    }
    std::fclose(fp);
    return true;
}

/// 取公共头里某个 API 的 Doxygen 块（从 "/**" 到 "*/"）
/// @param text 头文件全文；@param decl 该 API 的**声明片段**（须带参数表开头，
///              以免命中 @see 里的「名字()」写法）
/// @note 定位失败时返回空串 ⇒ 调用方的「块内必须含…」断言**必红**（不静默放过）
std::string DocBlock(const std::string& text, const char* decl)
{
    const size_t at = text.find(decl);
    if (at == std::string::npos) {
        return std::string();
    }
    const size_t begin = text.rfind("/**", at);
    const size_t end   = text.find("*/", at);
    if ((begin == std::string::npos) || (end == std::string::npos)) {
        return std::string();
    }
    return text.substr(begin, (end + 2) - begin);
}

/// 两个双精度是否**逐位**相同（位模式比较：整数比较，不是浮点比较）
bool BitSame(double a, double b)
{
    return std::bit_cast<uint64_t>(a) == std::bit_cast<uint64_t>(b);
}

/// 哨兵填充（用于验证"失败不写出参"）
void FillSentinel(uint8_t* p, size_t n)
{
    std::memset(p, kSentinel, n);
}

/// 缓冲是否全为哨兵
bool IsSentinel(const uint8_t* p, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        if (p[i] != kSentinel) {
            return false;
        }
    }
    return true;
}

/// 样本元素值：行主序下标线性化后取可精确表示的整数倍（避免任何舍入争议）
double Sample(int64_t r, int64_t c, int64_t cols)
{
    return static_cast<double>((r * cols) + c) * 0.5;
}

/// 列主序源缓冲：按列填充，并写入带隙毒值（证明带隙被跳过）
/// @param src   源缓冲（至少 lda*cols 个元素）
/// @param rows  行数；@param cols 列数；@param lda 行跨度
void FillColumnMajor(double* src, int64_t rows, int64_t cols, int64_t lda)
{
    for (int64_t c = 0; c < cols; ++c) {
        for (int64_t r = 0; r < lda; ++r) {
            const int64_t idx = (c * lda) + r;
            /* 带隙位（r >= rows）写毒值：若实现误读带隙，断言立刻失败 */
            src[idx] = (r < rows) ? Sample(r, c, cols) : -9999.0;
        }
    }
}

} /* namespace */

extern "C" int XmTest_CoreLayout_Run(void)
{
    xmt::Case c;

    /* ── 正路径：逐元素相等（位精确） ── */
    {
        const int64_t rows = 3;
        const int64_t cols = 4;
        const int64_t lda = 4;                       /* 无带隙 */
        double src[16] = {};                         /* 列主序源：lda * cols = 16 个元素 */
        double dst[12] = {};                         /* 行主序目标：rows * cols = 12 个元素 */
        FillColumnMajor(src, rows, cols, lda);

        XmErrBound err{};
        err.abs = 123.0;                            // 预置非零：成功必须被覆盖
        err.rel = 456.0;
        const XmStatus st = XmCore_CopyColumnMajorToRowMajor(src, rows, cols, lda, dst, &err);
        c.Status(st, XM_OK, "列主序 → 行主序：正常形状返回成功");
        c.Check(err.abs == 0.0, "成功路径：误差界 abs 被写为 0（位精确搬运）");
        c.Check(err.rel == 0.0, "成功路径：误差界 rel 被写为 0（位精确搬运）");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                c.Check(BitSame(dst[(r * cols) + cc], Sample(r, cc, cols)),
                        "列主序 → 行主序：逐元素逐位相等");
            }
        }
    }

    /* ── 带隙（lda > cols）：填充位必须被跳过 ── */
    {
        const int64_t rows = 2;
        const int64_t cols = 3;
        const int64_t lda = 5;                       /* 每列 2 个填充位（毒值 -9999） */
        double src[15] = {};
        double dst[6] = {};
        FillColumnMajor(src, rows, cols, lda);

        XmErrBound err{};
        const XmStatus st = XmCore_CopyColumnMajorToRowMajor(src, rows, cols, lda, dst, &err);
        c.Status(st, XM_OK, "带隙形状：返回成功");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                c.Check(BitSame(dst[(r * cols) + cc], Sample(r, cc, cols)),
                        "带隙形状：元素逐位相等（带隙被跳过）");
                c.Check(!BitSame(dst[(r * cols) + cc], -9999.0),
                        "带隙形状：毒值填充位未被搬进目标");
            }
        }
    }

    /* ── 逆方向：行主序 → 列主序 ── */
    {
        const int64_t rows = 2;
        const int64_t cols = 3;
        const int64_t ldc = 4;                       /* 目标列主序带隙 */
        double src[6] = {};
        double dst[12] = {};
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                src[(r * cols) + cc] = Sample(r, cc, cols);
            }
        }
        XmErrBound err{};
        const XmStatus st = XmCore_CopyRowMajorToColumnMajor(src, rows, cols, ldc, dst, &err);
        c.Status(st, XM_OK, "行主序 → 列主序：返回成功");
        c.Check(err.abs == 0.0, "行主序 → 列主序：误差界 abs 为 0");
        c.Check(err.rel == 0.0, "行主序 → 列主序：误差界 rel 为 0");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                c.Check(BitSame(dst[(cc * ldc) + r], Sample(r, cc, cols)),
                        "行主序 → 列主序：逐元素逐位相等");
            }
        }
    }

    /* ── 往返：一次往返必须逐位还原（不损失精度） ── */
    {
        const int64_t rows = 3;
        const int64_t cols = 2;
        const int64_t lda = 4;
        double src[8] = {};
        double rowMajor[6] = {};
        double back[8] = {};
        FillColumnMajor(src, rows, cols, lda);

        XmErrBound err{};
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, rows, cols, lda, rowMajor, &err), XM_OK,
                 "往返：列主序 → 行主序成功");
        c.Status(XmCore_CopyRowMajorToColumnMajor(rowMajor, rows, cols, lda, back, &err), XM_OK,
                 "往返：行主序 → 列主序成功");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                c.Check(BitSame(back[(cc * lda) + r], Sample(r, cc, cols)),
                        "往返：目标与源逐位相同（位精确搬运不损失精度）");
            }
        }
    }

    /* ── 负路径：跨度不足 / 尺寸非法 / 空指针 ── */
    {
        double src[12] = {};
        double dst[12] = {};
        XmErrBound err{};
        FillSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst);

        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 3, 4, 2, dst, &err), XM_BAD_PARAM,
                 "lda < rows 判坏参数（相邻列重叠 ⇒ 越界读）");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 3, 4, -1, dst, &err), XM_BAD_PARAM,
                 "负 lda 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 0, 4, 4, dst, &err), XM_BAD_PARAM,
                 "rows == 0 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, -1, 4, 4, dst, &err), XM_BAD_PARAM,
                 "rows < 0 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 3, 0, 4, dst, &err), XM_BAD_PARAM,
                 "cols == 0 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 3, -2, 4, dst, &err), XM_BAD_PARAM,
                 "cols < 0 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(nullptr, 3, 4, 4, dst, &err), XM_BAD_PARAM,
                 "源空指针判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 3, 4, 4, nullptr, &err), XM_BAD_PARAM,
                 "目标空指针判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 3, 4, 4, dst, nullptr), XM_BAD_PARAM,
                 "误差界出参为空判坏参数（03 篇 §3.3：err 必填）");
        c.Check(IsSentinel(reinterpret_cast<const uint8_t*>(dst), sizeof dst),
                "负路径：失败不写目标缓冲（22 篇 §3.1）");
        c.Check((err.abs == 0.0) && (err.rel == 0.0),
                "负路径：失败不写误差界出参（22 篇 §3.1）");
    }

    /* ── 负路径：行主序 → 列主序的同类守卫 ── */
    {
        double src[6] = {};
        double dst[12] = {};
        XmErrBound err{};
        FillSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst);

        c.Status(XmCore_CopyRowMajorToColumnMajor(src, 2, 3, 1, dst, &err), XM_BAD_PARAM,
                 "ldc < rows 判坏参数（越界写）");
        c.Status(XmCore_CopyRowMajorToColumnMajor(src, 0, 3, 3, dst, &err), XM_BAD_PARAM,
                 "行主序 → 列主序：rows == 0 判坏参数");
        c.Status(XmCore_CopyRowMajorToColumnMajor(src, 2, 0, 3, dst, &err), XM_BAD_PARAM,
                 "行主序 → 列主序：cols == 0 判坏参数");
        c.Status(XmCore_CopyRowMajorToColumnMajor(nullptr, 2, 3, 3, dst, &err), XM_BAD_PARAM,
                 "行主序 → 列主序：源空指针判坏参数");
        c.Status(XmCore_CopyRowMajorToColumnMajor(src, 2, 3, 3, nullptr, &err), XM_BAD_PARAM,
                 "行主序 → 列主序：目标空指针判坏参数");
        c.Check(IsSentinel(reinterpret_cast<const uint8_t*>(dst), sizeof dst),
                "行主序 → 列主序：负路径不写目标缓冲");
    }

    /* ── 负路径：尺寸乘积溢出（不得静默截断、不得崩溃） ── */
    {
        double src[4] = {};
        double dst[4] = {};
        XmErrBound err{};
        FillSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst);
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, INT64_MAX, 2, 2, dst, &err), XM_BAD_PARAM,
                 "元素总数溢出 int64 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, 2, INT64_MAX, INT64_MAX, dst, &err),
                 XM_BAD_PARAM, "列数溢出 int64 判坏参数");
        c.Status(XmCore_CopyRowMajorToColumnMajor(src, INT64_MAX, INT64_MAX, INT64_MAX, dst, &err),
                 XM_BAD_PARAM, "行主序 → 列主序：尺寸乘积溢出判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(src, INT64_MAX, 2, 2, 8, dst), XM_BAD_PARAM,
                 "字节档：元素总数溢出 int64 判坏参数");
        c.Check(IsSentinel(reinterpret_cast<const uint8_t*>(dst), sizeof dst),
                "溢出路径：失败不写目标缓冲");
    }

    /* ── 字节宽度泛型档（跨层复用的那一份实现） ── */
    {
        const int64_t rows = 2;
        const int64_t cols = 2;
        const int64_t lda = 3;
        const int64_t elemBytes = 4;                 /* 以 4 字节为单元搬 int32 */
        uint8_t src[6 * 4] = {};
        uint8_t dst[4 * 4] = {};
        for (int64_t cc = 0; cc < cols; ++cc) {
            for (int64_t r = 0; r < lda; ++r) {
                const int64_t e = (cc * lda) + r;
                const uint8_t v = static_cast<uint8_t>((r < rows) ? ((r * cols) + cc) : 0xEE);
                for (int64_t b = 0; b < elemBytes; ++b) {
                    src[(e * elemBytes) + b] = static_cast<uint8_t>(v + b);
                }
            }
        }
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(src, rows, cols, lda, elemBytes, dst), XM_OK,
                 "字节档：正常形状返回成功");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                const int64_t srcElem = (cc * lda) + r;
                const int64_t dstElem = (r * cols) + cc;
                bool same = true;
                for (int64_t b = 0; b < elemBytes; ++b) {
                    same = same && (dst[(dstElem * elemBytes) + b] ==
                                    src[(srcElem * elemBytes) + b]);
                }
                c.Check(same, "字节档：逐元素逐字节相等");
            }
        }
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(src, rows, cols, lda, 0, dst), XM_BAD_PARAM,
                 "字节档：元素宽度为 0 判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(src, rows, cols, lda, -1, dst), XM_BAD_PARAM,
                 "字节档：负元素宽度判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(nullptr, rows, cols, lda, elemBytes, dst),
                 XM_BAD_PARAM, "字节档：源空指针判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(src, rows, cols, lda, elemBytes, nullptr),
                 XM_BAD_PARAM, "字节档：目标空指针判坏参数");
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(src, rows, cols, cols - 1, elemBytes, dst),
                 XM_BAD_PARAM, "字节档：lda < rows 判坏参数");
    }

    /* ── 与 L11 路径交叉对账（同一份列主序输入 ⇒ 两条入口结果逐位相同） ── */
    {
        const int64_t rows = 2;
        const int64_t cols = 3;
        const int64_t lda = 4;                       /* 带隙：L11 侧也走带隙 */
        double src[12] = {};
        double byCore[6] = {};
        FillColumnMajor(src, rows, cols, lda);

        XmErrBound err{};
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, rows, cols, lda, byCore, &err), XM_OK,
                 "交叉对账：Core 原语成功");

        XmForeignView foreign{};
        foreign.structSize = static_cast<uint32_t>(sizeof(XmForeignView));
        foreign.dtype = XM_DTYPE_F64;
        foreign.rows = rows;
        foreign.cols = cols;
        foreign.lda = lda;
        foreign.data = src;
        foreign.columnMajor = 1U;

        double byPlatform[6] = {};
        XmArrayView view{};
        int64_t needed = 0;
        const XmStatus pst =
            XmPlatform_ViewFromColumnMajor(&foreign, byPlatform, static_cast<int64_t>(sizeof byPlatform),
                                           &view, &needed);
        c.Status(pst, XM_OK, "交叉对账：L11 的列主序交入成功");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                c.Check(BitSame(byCore[(r * cols) + cc], byPlatform[(r * cols) + cc]),
                        "交叉对账：L11 路径与 Core 原语逐位相同（单一实现点）");
            }
        }
    }

    /* ── 负路径：`cols <= lda < rows` 区间必须被拒（26 篇 A-198 的测试盲区）──
     * 机制：列主序的读区间是 `(cols-1)*lda + rows` 个元素 ⇒ 跨度下界若取 `cols`，
     * 则「`cols` ≤ `lda` < `rows`」这一区间**合法** ⇒ 相邻列**重叠** ⇒ 静默算错
     * ⇒ 本块断言该区间**必须被拒**，且**没有发生搬运**（目标缓冲一个字节都没被
     * 改写、误差界一个字段都没被改写）⇒ ★ **能咬**：把校验改回「跨度下界取
     * `cols`」⇒ 状态码断言与搬运断言**同时必红**。
     * ★ 源缓冲**恰好**只有「实现若不校验就会读到」的长度 ⇒ 任何越界读都会越出
     *   该数组（消毒器可直接抓到）。
     */
    {
        const int64_t rows = 5;
        const int64_t cols = 2;
        const int64_t lda  = 2;                 /* cols <= lda < rows（2 <= 2 < 5）*/
        /* 读区间长度 = (cols-1)*lda + rows = 7 ⇒ 源缓冲恰好 7 个元素 */
        double src[7] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0};
        double dst[10] = {};
        XmErrBound err{};
        err.abs = 123.0;                        /* 预置非零：失败必须不写 */
        err.rel = 456.0;
        FillSentinel(reinterpret_cast<uint8_t*>(dst), sizeof dst);

        c.Status(XmCore_CopyColumnMajorToRowMajor(src, rows, cols, lda, dst, &err), XM_BAD_PARAM,
                 "列主序 → 行主序：cols <= lda < rows 判坏参数（相邻列重叠 ⇒ 越界读）");
        c.Check(IsSentinel(reinterpret_cast<const uint8_t*>(dst), sizeof dst),
                "负路径：失败不写目标缓冲 ⇒ 没有搬运、没有越界读（22 篇 §3.1）");
        c.Check(BitSame(err.abs, 123.0) && BitSame(err.rel, 456.0),
                "负路径：失败不写误差界出参（22 篇 §3.1）");

        /* 字节档同款（宽度泛型档与 typed 档是同一份判据） */
        uint8_t srcBytes[7 * 8] = {};
        uint8_t dstBytes[10 * 8] = {};
        FillSentinel(dstBytes, sizeof dstBytes);
        c.Status(XmCore_CopyColumnMajorToRowMajorBytes(srcBytes, rows, cols, lda, 8, dstBytes),
                 XM_BAD_PARAM, "字节档：cols <= lda < rows 判坏参数");
        c.Check(IsSentinel(dstBytes, sizeof dstBytes), "字节档：负路径不写目标缓冲");

        /* 下界下方一格：`lda == rows - 1` 同样必须被拒 */
        {
            double src2[5] = {};
            double dst2[6] = {};
            XmErrBound err2{};
            FillSentinel(reinterpret_cast<uint8_t*>(dst2), sizeof dst2);
            c.Status(XmCore_CopyColumnMajorToRowMajor(src2, 3, 2, 2, dst2, &err2), XM_BAD_PARAM,
                     "列主序 → 行主序：lda == rows - 1（下界下方一格）判坏参数");
            c.Check(IsSentinel(reinterpret_cast<const uint8_t*>(dst2), sizeof dst2),
                    "负路径：下界下方一格同样不写目标缓冲");
        }
    }

    /* ── 边界：新跨度下界的边界本身（`lda == rows`）必须被接受 ───────────── */
    {
        const int64_t rows = 3;
        const int64_t cols = 2;
        const int64_t lda  = 3;                 /* 恰在下界上 */
        double src[6] = {};                     /* 读区间 = (cols-1)*lda + rows = 6 */
        double dst[6] = {};
        FillColumnMajor(src, rows, cols, lda);

        XmErrBound err{};
        c.Status(XmCore_CopyColumnMajorToRowMajor(src, rows, cols, lda, dst, &err), XM_OK,
                 "列主序 → 行主序：lda == rows（下界本身）判成功");
        for (int64_t r = 0; r < rows; ++r) {
            for (int64_t cc = 0; cc < cols; ++cc) {
                c.Check(BitSame(dst[(r * cols) + cc], Sample(r, cc, cols)),
                        "列主序 → 行主序：下界边界的元素逐位相等");
            }
        }
    }

    /* ── 承诺面机械核对：跨度下界与容量口径（26 篇 A-196 的病根）───────────
     * A-196 抓到的「公共头布局注释撒谎」，其根因是**这类注释从未被机械核对过**
     * ⇒ ⇒ 本块扫描公共头源码文本：断言 ① 跨度下界逐字写为 `rows`；② 旧下界
     * （`cols`）已不在承诺里；③ 容量口径逐字为 `(cols - 1) * lda + rows`。
     * ★ **能咬**：把公共头改回旧口径 ⇒ 断言必红。
     */
#ifdef XM_TEST_SOURCE_ROOT
    {
        const std::string root = XM_TEST_SOURCE_ROOT;
        std::string text;
        const bool ok = ReadWholeFile((root + "/include/XMath/Core/Layout.h").c_str(), &text);
        c.Check(ok, "承诺面：能读到 Core/Layout.h（源码扫描的前置条件）");
        const std::string doc = DocBlock(text, "XmCore_CopyColumnMajorToRowMajor(const");
        c.Check(!doc.empty(), "承诺面：能定位到列主序原语的 Doxygen 块");
        c.Check(doc.find("须 >= rows") != std::string::npos, "承诺面：跨度下界写为 rows");
        c.Check(doc.find("须 >= cols") == std::string::npos,
                "承诺面：旧的跨度下界（cols）已不在承诺里");
        c.Check(doc.find("lda < cols") == std::string::npos,
                "承诺面：旧的跨度下界判据（lda < cols）已不在承诺里");
        c.Check(doc.find("(cols - 1) * lda + rows") != std::string::npos,
                "承诺面：容量口径为 (cols - 1) * lda + rows 个元素");
    }
#endif

    return c.Report("CoreLayout");
}
