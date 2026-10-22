/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestPlatformProbe.cpp
 *  模块:   tests/Unit/Platform（L11 数值平台） / 能力探测与互操作套件
 *  职责:   能力探测与 Core/Class.h 同源、绑定语义接缝、外部缓冲区交入、公共面卫生
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **能力探测必须与 `Core/Class.h` 同一口径**（本层硬约束）：若平台层自建
 *      一份"后端可用性"表，就会出现两套能力口径 ⇒ 本套件逐条断言"平台后端位
 *      ⇔ Core 能力位"的对应关系成立，并断言对照表函数给出的映射一致。
 *
 *      **能力探测是运行时的，不是编译期的**（15 篇 §4.4）：本套件断言运行时
 *      查询成功、能力集版本号非零、缺后端时**语义不变**（后端位全 0 也不影响
 *      任何数值结果——本层本就不做数学）。
 *
 *      **绑定语义只暴露"值"与"只读借用"**（C-09 未裁 ⇒ 本层只提供接缝）：
 *      写入请求**恒被拒**是本套件的核心负路径断言。
 *
 *      **公共面不得泄漏 C++ 库类型**（24 篇 §4）：本套件扫描本层六个公共头，
 *      断言其中不出现 `std::optional` / `std::variant` / `std::string` /
 *      `std::vector` ⇒ 这条约束是**可执行**的，不靠 review 口头保证。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Case.h、XMath/Core/Class.h、XMath/Platform/Binding.h、
 *          XMath/Platform/Capability.h、XMath/Platform/Interop.h
 *  导出:   XmTest_PlatformProbe_Run
 *  不变量: ① 每次断言对 asserts 恰 +1；
 *          ② 失败数 > 0 ⇒ 返回码非 0
 *  线程:   单线程（单元层）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  预留骨架（层负责人预登记；组员待填充）
 *      2026-10-22  rev2  填充真实断言（L11-T1：能力探测 / 绑定语义 / 互操作 / 公共面卫生）
 *============================================================================*/
#include "Framework/Case.h"

#include "XMath/Core/Class.h"
#include "XMath/Platform/Binding.h"
#include "XMath/Platform/Capability.h"
#include "XMath/Platform/Interop.h"

#include <cctype>
#include <cstdio>
#include <cstring>
#include <string>

namespace {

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

/// 文本里是否存在"形如 `XmPlatform_<名字>(` 且名字以 L 结尾"的公开入口
/// @note 只认**紧跟左括号**的名字 ⇒ 盒式头的"导出"清单里的名字不会被误判。
bool HasLongDoubleEntry(const std::string& text)
{
    const char* kPrefix = "XmPlatform_";
    const size_t kPrefixLen = std::strlen(kPrefix);
    size_t pos = text.find(kPrefix);
    while (pos != std::string::npos) {
        const size_t start = pos + kPrefixLen;
        size_t end         = start;
        while ((end < text.size()) &&
               ((std::isalnum(static_cast<unsigned char>(text[end])) != 0) || (text[end] == '_'))) {
            ++end;
        }
        if ((end < text.size()) && (text[end] == '(') && (end > start)) {
            const std::string name = text.substr(start, end - start);
            if (name[name.size() - 1U] == 'L') {
                return true;
            }
        }
        pos = text.find(kPrefix, pos + 1U);
    }
    return false;
}

/// 本层的六个公共头（源码扫描面）
const char* const kPublicHeaders[6] = {
    "include/XMath/Platform/Array.h",  "include/XMath/Platform/Buffer.h",
    "include/XMath/Platform/Serialize.h", "include/XMath/Platform/Capability.h",
    "include/XMath/Platform/Binding.h", "include/XMath/Platform/Interop.h",
};

} /* namespace */

extern "C" int XmTest_PlatformProbe_Run(void)
{
    xmt::Case c;

    /* ── 能力探测：结构与自洽 ───────────────────────────────────────────── */
    XmPlatformCaps caps{};
    caps.structSize = static_cast<uint32_t>(sizeof(XmPlatformCaps));
    c.Status(XmPlatform_Capabilities(&caps), XM_OK, "能力：运行时查询成功");
    c.Check(caps.structSize == static_cast<uint32_t>(sizeof(XmPlatformCaps)),
            "能力：结构体版本号被回填");
    c.Check(caps.version > 0U, "能力：能力集版本号非零");
    c.Check((caps.features & XM_FEATURE_SERIALIZE) != 0U, "能力：序列化特性可用");
    c.Check((caps.features & XM_FEATURE_BINDING_SEMANTICS) != 0U, "能力：绑定语义接缝可用");
    c.Check(caps.tierF32 == 1U && caps.tierF64 == 1U, "能力：f32 / f64 档可用");
    {
        XmPlatformCaps bad{};
        bad.structSize = 777U;
        c.Status(XmPlatform_Capabilities(&bad), XM_BAD_PARAM, "能力：版本号不匹配判坏参数");
        c.Status(XmPlatform_Capabilities(nullptr), XM_BAD_PARAM, "能力：空出参判坏参数");
    }

    /* ── 能力探测与 Core/Class.h 同源（逐条对应）────────────────────────── */
    {
        const bool hasExact = XmClass_HasCapability(XM_CLASS_ARITH, XM_CAP_EXACT_ARITH);
        const bool hasMulti = XmClass_HasCapability(XM_CLASS_ARITH, XM_CAP_MULTIPRECISION);
        const bool hasBlas  = XmClass_HasCapability(XM_CLASS_LINALG, XM_CAP_BLAS);
        const bool hasGpu   = XmClass_HasCapability(XM_CLASS_GPU, XM_CAP_GPU);
        c.Check(((caps.backends & XM_PLATFORM_BACKEND_GMP) != 0U) == hasExact,
                "能力：GMP 位与 Core 的 XM_CAP_EXACT_ARITH 同源");
        c.Check(((caps.backends & XM_PLATFORM_BACKEND_MPFR) != 0U) == hasMulti,
                "能力：MPFR 位与 Core 的 XM_CAP_MULTIPRECISION 同源");
        c.Check(((caps.backends & XM_PLATFORM_BACKEND_LAPACK) != 0U) == hasBlas,
                "能力：LAPACK 位与 Core 的 XM_CAP_BLAS 同源");
        c.Check(((caps.backends & XM_PLATFORM_BACKEND_BLAS) != 0U) == hasBlas,
                "能力：BLAS 位与 Core 的 XM_CAP_BLAS 同源");
        c.Check(((caps.backends & XM_PLATFORM_BACKEND_CUDA) != 0U) == hasGpu,
                "能力：CUDA 位与 Core 的 XM_CAP_GPU 同源");

        XmCapability mapped = XM_CAP_NONE;
        c.Status(XmPlatform_BackendCapability(XM_PLATFORM_BACKEND_LAPACK, &mapped), XM_OK,
                 "能力：后端位映射查询成功");
        c.Check(mapped == XM_CAP_BLAS, "能力：LAPACK 映射到 Core 的 XM_CAP_BLAS");
        c.Status(XmPlatform_BackendCapability(XM_PLATFORM_BACKEND_GMP, &mapped), XM_OK,
                 "能力：后端位映射查询成功（GMP）");
        c.Check(mapped == XM_CAP_EXACT_ARITH, "能力：GMP 映射到 Core 的 XM_CAP_EXACT_ARITH");
        c.Status(XmPlatform_BackendCapability(0x8000U, &mapped), XM_BAD_PARAM,
                 "能力：未登记的后端位判坏参数");
        c.Status(XmPlatform_BackendCapability(XM_PLATFORM_BACKEND_GMP, nullptr), XM_BAD_PARAM,
                 "能力：空出参判坏参数");
    }

    /* ── 能力探测是运行时的：重复查询结果一致（无副作用、无状态）────────── */
    {
        XmPlatformCaps again{};
        again.structSize = static_cast<uint32_t>(sizeof(XmPlatformCaps));
        c.Status(XmPlatform_Capabilities(&again), XM_OK, "能力：重复查询成功");
        c.Check(again.backends == caps.backends, "能力：重复查询的后端位一致（无状态）");
        c.Check(again.features == caps.features, "能力：重复查询的特性位一致（无状态）");
        c.Check(again.version == caps.version, "能力：重复查询的版本号一致（无状态）");
    }

    /* ── tierLongDouble 的语义：内部存在，而非"公开可用"────────────────── */
#ifdef XM_TEST_SOURCE_ROOT
    {
        const std::string root = XM_TEST_SOURCE_ROOT;
        bool sawLongDoubleEntry = false;
        bool sawAnyHeader = false;
        for (int i = 0; i < 6; ++i) {
            std::string text;
            const bool ok = ReadWholeFile((root + "/" + kPublicHeaders[i]).c_str(), &text);
            c.Check(ok, "能力：能读到公共头（源码扫描的前置条件）");
            if (!ok) {
                continue;
            }
            sawAnyHeader = true;
            /* 公开的 L 档入口形如 `XmPlatform_<名字>L(`；本层**不得**有。 */
            if (HasLongDoubleEntry(text)) {
                sawLongDoubleEntry = true;
            }
        }
        c.Check(sawAnyHeader, "能力：公共头扫描面非空（扫描真的跑了）");
        c.Check(!sawLongDoubleEntry,
                "能力：平台层无公开的 L 档入口（tierLongDouble 只表示内部存在）");
    }
#endif

    /* ── 公共面不得泄漏 C++ 库类型（24 篇 §4）──────────────────────────── */
#ifdef XM_TEST_SOURCE_ROOT
    {
        const std::string root = XM_TEST_SOURCE_ROOT;
        const char* const banned[4] = {"std::optional", "std::variant", "std::string", "std::vector"};
        bool leaked = false;
        bool scanned = false;
        for (int i = 0; i < 6; ++i) {
            std::string text;
            if (!ReadWholeFile((root + "/" + kPublicHeaders[i]).c_str(), &text)) {
                continue;
            }
            scanned = true;
            for (int b = 0; b < 4; ++b) {
                if (text.find(banned[b]) != std::string::npos) {
                    leaked = true;
                }
            }
        }
        c.Check(scanned, "卫生：公共头扫描面非空（扫描真的跑了）");
        c.Check(!leaked, "卫生：公共头不含 std::optional / variant / string / vector");
    }
#endif

    /* ── 绑定语义：只读借用（零拷贝）与值语义（副本）────────────────────── */
    {
        double data[4] = {1.0, 2.0, 3.0, 4.0};
        const int64_t dims[1] = {4};
        XmArrayView view{};
        c.Status(XmPlatform_MakeArrayView(XM_DTYPE_F64, dims, 1, data, &view), XM_OK,
                 "绑定：构造样本视图");

        XmBindingLease lease{};
        XmArrayView leased{};
        c.Status(XmPlatform_BindingLeaseView(&view, &lease, &leased), XM_OK,
                 "绑定：只读借用视图成功");
        c.Check(leased.data == view.data, "绑定：只读借用是零拷贝（基址不变）");
        c.Check(lease.structSize == static_cast<uint32_t>(sizeof(XmBindingLease)),
                "绑定：租约版本号被回填");
        c.Status(XmPlatform_BindingCheckLease(&lease), XM_OK, "绑定：租约校验通过");
        {
            XmBindingLease bad{};
            bad.structSize = 777U;
            c.Status(XmPlatform_BindingCheckLease(&bad), XM_BAD_PARAM,
                     "绑定：租约版本号不匹配判坏参数");
            c.Status(XmPlatform_BindingCheckLease(nullptr), XM_BAD_PARAM, "绑定：空租约判坏参数");
        }

        /* 写入请求恒被拒（可写引用语义不暴露） */
        c.Status(XmPlatform_BindingRequestWrite(&lease), XM_UNSUPPORTED,
                 "绑定：写入请求恒被拒（不暴露可写引用语义）");
        c.Status(XmPlatform_BindingRequestWrite(nullptr), XM_UNSUPPORTED,
                 "绑定：空租约的写入请求同样被拒");

        /* 值语义：副本的修改不回流 */
        const double expected[4] = {1.0, 2.0, 3.0, 4.0};
        double copy[4] = {0.0, 0.0, 0.0, 0.0};
        XmErrBound err = XmErrBound_Abs(0.0);
        c.Status(XmPlatform_BindingValueCopy(&view, copy, sizeof copy, &err), XM_OK,
                 "绑定：值语义副本成功");
        c.Check(std::memcmp(copy, data, sizeof data) == 0, "绑定：副本内容与源一致");
        copy[0] = 99.0;
        c.Check(std::memcmp(data, expected, sizeof expected) == 0,
                "绑定：修改副本不回流到源（值语义）");
    }

    /* ── 外部缓冲区交入：零拷贝视图 + 契约 ─────────────────────────────── */
    {
        double ext[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
        XmForeignView foreign{};
        foreign.structSize = static_cast<uint32_t>(sizeof(XmForeignView));
        foreign.dtype      = XM_DTYPE_F64;
        foreign.rows       = 2;
        foreign.cols       = 3;
        foreign.lda        = 3;
        foreign.data       = ext;
        foreign.columnMajor = 0U;

        XmArrayView view{};
        c.Status(XmPlatform_ViewFromRowMajor(&foreign, &view), XM_OK, "互操作：行主序交入成功");
        c.Check(view.ndim == 2 && view.dims[0] == 2 && view.dims[1] == 3,
                "互操作：交入视图的形状正确");
        c.Check(view.strides[0] == 3 && view.strides[1] == 1, "互操作：交入视图的步长以元素计");
        c.Check(view.data == ext, "互操作：行主序交入是零拷贝（基址不变）");
        c.Check(view.owner == nullptr && view.retain == nullptr && view.release == nullptr,
                "互操作：外部缓冲的视图不接管寿命（owner/retain/release 皆空）");

        /* lda < cols ⇒ 越界读 ⇒ 判坏参数（15 篇 §6 锚点 15） */
        XmForeignView bad = foreign;
        bad.lda = 2;
        c.Status(XmPlatform_ViewFromRowMajor(&bad, &view), XM_BAD_PARAM,
                 "互操作：lda < cols 判坏参数（防越界读）");
        c.Status(XmPlatform_ViewFromRowMajor(nullptr, &view), XM_BAD_PARAM,
                 "互操作：空描述判坏参数");
        c.Status(XmPlatform_ViewFromRowMajor(&foreign, nullptr), XM_BAD_PARAM,
                 "互操作：空出参判坏参数");
        {
            XmForeignView badSize = foreign;
            badSize.structSize = 777U;
            c.Status(XmPlatform_ViewFromRowMajor(&badSize, &view), XM_BAD_PARAM,
                     "互操作：版本号不匹配判坏参数");
        }
        {
            XmForeignView wrong = foreign;
            wrong.columnMajor = 1U;
            c.Status(XmPlatform_ViewFromRowMajor(&wrong, &view), XM_BAD_PARAM,
                     "互操作：行主序接口拒绝列主序描述");
        }
    }

    /* ── 外部缓冲区交入：列主序 ⇒ 必然拷贝（行主序视图）────────────────── */
    {
        /* 列主序 2×3（lda = 3 ⇒ 缓冲须容纳 lda×cols = 9 个元素）：
         *   [1 3 5; 2 4 6] ⇒ 列 0 = {1,2}，列 1 = {3,4}，列 2 = {5,6} */
        double colMajor[9] = {1.0, 2.0, 0.0, 3.0, 4.0, 0.0, 5.0, 6.0, 0.0};
        XmForeignView foreign{};
        foreign.structSize  = static_cast<uint32_t>(sizeof(XmForeignView));
        foreign.dtype       = XM_DTYPE_F64;
        foreign.rows        = 2;
        foreign.cols        = 3;
        foreign.lda         = 3;
        foreign.data        = colMajor;
        foreign.columnMajor = 1U;

        double dst[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        int64_t needed = 0;
        XmArrayView view{};
        c.Status(XmPlatform_ViewFromColumnMajor(&foreign, dst, static_cast<int64_t>(sizeof dst),
                                                 &view, &needed),
                 XM_OK, "互操作：列主序交入成功（必然拷贝）");
        c.Check(needed == 6 * 8, "互操作：列主序路径的需求字节数正确");
        {
            const double expected[6] = {1.0, 3.0, 5.0, 2.0, 4.0, 6.0};
            c.Check(std::memcmp(dst, expected, sizeof expected) == 0,
                    "互操作：列主序 → 行主序的重排结果正确");
        }
        c.Check(view.strides[0] == 3 && view.strides[1] == 1, "互操作：产出视图是行主序");
        c.Check(view.data == dst, "互操作：产出视图指向调用方的目标缓冲");

        /* 容量不足 ⇒ XM_OVERFLOW 且写需求数 */
        int64_t need2 = 0;
        c.Status(XmPlatform_ViewFromColumnMajor(&foreign, dst, 8, &view, &need2), XM_OVERFLOW,
                 "互操作：列主序路径容量不足判溢出");
        c.Check(need2 == 6 * 8, "互操作：溢出时写入的需求字节数正确");
        {
            XmForeignView wrong = foreign;
            wrong.columnMajor = 0U;
            int64_t need3 = 0;
            c.Status(XmPlatform_ViewFromColumnMajor(&wrong, dst, static_cast<int64_t>(sizeof dst),
                                                     &view, &need3),
                     XM_BAD_PARAM, "互操作：列主序接口拒绝行主序描述");
        }
        {
            XmForeignView bad = foreign;
            bad.lda = 1;
            int64_t need4 = 0;
            c.Status(XmPlatform_ViewFromColumnMajor(&bad, dst, static_cast<int64_t>(sizeof dst),
                                                     &view, &need4),
                     XM_BAD_PARAM, "互操作：列主序路径同样校验 lda < cols");
        }
    }

    return c.Report("PlatformProbe");
}
