/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   TestLinalgStructure.cpp
 *  模块:   tests/Unit/Linalg/Contract（结构纪律）
 *  职责:   结构纪律的验收锚点 27–29：公共头零后端命中、源文件后端名受守卫、
 *          不重写通用稠密 LA 内核
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **结构纪律也是可判定断言**：07 篇 §6 的锚点 27–29 本质是"对某目录做
 *      关键字扫描"，本文件把该扫描搬进测试 ⇒ 结构纪律随每次 ctest 一起执行，
 *      不依赖"记得跑门禁"。
 *
 *      **扫描的是"代码"而不是"文本"**：注释与字符串字面量里的后端名不算命中
 *      （否则盒式头里一句说明就会把锚点判红）；命中位置按**行号**记录，便于
 *      判断"是否落在守卫内"。
 *
 *      **守卫判定**：合法出现只有两种形态——① 预处理条件里出现
 *      `XM_HAVE_LAPACK` 宏名；② 落在 `#if XM_HAVE_LAPACK` ... `#endif` 区间内。
 *------------------------------------------------------------------------------
 *  依赖:   Framework/Assert.h、Framework/Case.h（<filesystem>/<fstream> 标准库）
 *  导出:   XmTest_LinalgStructure_Run
 *  不变量: 本套件全绿 ⇒ 公共头零后端命中、源文件的后端名只在守卫内、
 *          源文件不含任何成熟库的稠密 LA 例程名
 *  线程:   单线程
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "Framework/Assert.h"
#include "Framework/Case.h"

#ifndef XM_TEST_SOURCE_ROOT
#error "XM_TEST_SOURCE_ROOT 未定义：结构纪律断言需要源码根目录（由 tests/CMakeLists.txt 注入）"
#endif

namespace {

namespace fs = std::filesystem;

/// 读文件全文（失败返回 false）
bool ReadFile(const fs::path& path, std::string& out)
{
    std::ifstream f(path, std::ios::binary);
    if (!f) {
        return false;
    }
    out.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    return true;
}

/// 全部转小写（后端名的命中判定用大小写不敏感）
std::string Lower(const std::string& s)
{
    std::string r = s;
    std::transform(r.begin(), r.end(), r.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return r;
}

/// 把注释与字符串字面量挖成空格（保留换行 ⇒ 行号不变）
std::string StripCommentsAndStrings(const std::string& text)
{
    std::string out;
    out.reserve(text.size());
    size_t i = 0;
    const size_t n = text.size();
    while (i < n) {
        const char ch = text[i];
        if ((ch == '/') && (i + 1 < n) && (text[i + 1] == '/')) {
            while ((i < n) && (text[i] != '\n')) {
                out.push_back(' ');
                ++i;
            }
            continue;
        }
        if ((ch == '/') && (i + 1 < n) && (text[i + 1] == '*')) {
            const size_t end = text.find("*/", i + 2);
            const size_t stop = (end == std::string::npos) ? n : (end + 2);
            for (size_t k = i; k < stop; ++k) {
                out.push_back((text[k] == '\n') ? '\n' : ' ');
            }
            i = stop;
            continue;
        }
        if ((ch == '"') || (ch == '\'')) {
            const char quote = ch;
            out.push_back(' ');
            ++i;
            while (i < n) {
                if (text[i] == '\\' && (i + 1 < n)) {
                    out.push_back(' ');
                    out.push_back(' ');
                    i += 2;
                    continue;
                }
                if (text[i] == quote) {
                    out.push_back(' ');
                    ++i;
                    break;
                }
                out.push_back((text[i] == '\n') ? '\n' : ' ');
                ++i;
            }
            continue;
        }
        out.push_back(ch);
        ++i;
    }
    return out;
}

/// 收集目录下的指定扩展名文件（递归）
std::vector<fs::path> CollectFiles(const fs::path& root, const std::string& ext)
{
    std::vector<fs::path> out;
    if (!fs::exists(root)) {
        return out;
    }
    for (const auto& entry : fs::recursive_directory_iterator(root)) {
        if (!entry.is_regular_file()) {
            continue;
        }
        if (entry.path().extension().string() == ext) {
            out.push_back(entry.path());
        }
    }
    std::sort(out.begin(), out.end());
    return out;
}

/// 行首空白裁剪
std::string Trim(const std::string& s)
{
    size_t b = 0;
    while ((b < s.size()) && (s[b] == ' ' || s[b] == '\t')) {
        ++b;
    }
    size_t e = s.size();
    while ((e > b) && (s[e - 1] == ' ' || s[e - 1] == '\t' || s[e - 1] == '\r')) {
        --e;
    }
    return s.substr(b, e - b);
}

/// 成熟库的稠密 LA 例程名（锚点 29 的关键字表）
const char* const kLapackRoutineNames[] = {
    "dgetrf_", "dgetri_", "dgeqrf_", "dgeqp3_", "dorgqr_", "dormqr_", "dpotrf_",
    "dpotri_", "dpbtrf_", "dgesvd_", "dgesdd_", "dgesv_", "dsytrf_", "dsyev_",
    "dsyevd_", "dgbsv_", "dgbtrf_", "dtrtrs_", "dtrsv_", "dgerfs_", "dgecon_",
    "dpbcon_", "dbdsqr_", "dbdsv_", "dorgbr_", "dsytrd_", "dorgtr_",
};

} /* namespace */

int XmTest_LinalgStructure_Run(void)
{
    xmt::Case c;
    c.Reset();

    const fs::path root(XM_TEST_SOURCE_ROOT);
    const fs::path publicDir = root / "include" / "XMath" / "Linalg";
    const fs::path srcDir = root / "src" / "Linalg";

    const std::vector<fs::path> publicHeaders = CollectFiles(publicDir, ".h");
    const std::vector<fs::path> srcFiles = CollectFiles(srcDir, ".cpp");
    const std::vector<fs::path> srcHeaders = CollectFiles(srcDir, ".h");

    c.Check(!publicHeaders.empty(), "结构纪律：公共头目录非空（扫描确实执行了）");
    c.Check(srcFiles.size() >= 10, "结构纪律：源文件目录非空（扫描确实执行了）");

    /* ── 锚点 27：公共头全文零后端命中 ── */
    {
        int64_t lapackHits = 0;
        int64_t cblasHits = 0;
        for (const auto& f : publicHeaders) {
            std::string text;
            if (!ReadFile(f, text)) {
                c.Check(false, "结构纪律：公共头可读");
                continue;
            }
            const std::string low = Lower(text);
            size_t pos = low.find("lapack");
            while (pos != std::string::npos) {
                ++lapackHits;
                pos = low.find("lapack", pos + 1);
            }
            pos = low.find("cblas");
            while (pos != std::string::npos) {
                ++cblasHits;
                pos = low.find("cblas", pos + 1);
            }
        }
        c.Check(lapackHits == 0, "锚点 27：公共头对 lapack 的命中数为 0");
        c.Check(cblasHits == 0, "锚点 27：公共头对 cblas 的命中数为 0");
    }

    /* ── 锚点 28：源文件的后端名只在守卫内 ── */
    {
        std::vector<fs::path> all = srcFiles;
        all.insert(all.end(), srcHeaders.begin(), srcHeaders.end());
        int64_t illegalHits = 0;
        int64_t legalHits = 0;
        int64_t wrongFileHits = 0;
        for (const auto& f : all) {
            std::string text;
            if (!ReadFile(f, text)) {
                c.Check(false, "结构纪律：源文件可读");
                continue;
            }
            const bool isBackendFile = (f.filename() == "BackendLapack.cpp");
            const std::string code = StripCommentsAndStrings(text);
            size_t pos = 0;
            int64_t line = 1;
            int64_t guardDepth = 0;
            size_t scan = 0;
            while (scan < code.size()) {
                const size_t eol = code.find('\n', scan);
                const std::string lineText =
                    Trim(code.substr(scan, ((eol == std::string::npos) ? code.size() : eol) - scan));
                const std::string lowLine = Lower(lineText);
                if (lowLine.find("lapack") != std::string::npos) {
                    const bool isGuardDirective =
                        (lineText.rfind("#if", 0) == 0) || (lineText.rfind("#elif", 0) == 0);
                    if (isBackendFile && (isGuardDirective || (guardDepth > 0))) {
                        ++legalHits;
                    } else if (isBackendFile) {
                        ++illegalHits;
                    } else {
                        ++wrongFileHits;
                    }
                }
                if (lineText.rfind("#if", 0) == 0) {
                    if (lowLine.find("xm_have_lapack") != std::string::npos) {
                        ++guardDepth;
                    }
                } else if (lineText.rfind("#endif", 0) == 0) {
                    if (guardDepth > 0) {
                        --guardDepth;
                    }
                }
                if (eol == std::string::npos) {
                    break;
                }
                scan = eol + 1;
                ++line;
            }
            (void)pos;
            (void)line;
        }
        c.Check(wrongFileHits == 0, "锚点 28：后端名只允许命中 BackendLapack.cpp");
        c.Check(illegalHits == 0, "锚点 28：BackendLapack.cpp 的后端名全部在守卫内");
        c.Check(legalHits > 0, "锚点 28：守卫内的后端名确实被扫到（扫描不是空跑）");
    }

    /* ── 锚点 29：不重写通用稠密 LA 内核（例程名命中数为 0） ── */
    {
        int64_t routineHits = 0;
        std::vector<fs::path> all = srcFiles;
        all.insert(all.end(), srcHeaders.begin(), srcHeaders.end());
        for (const auto& f : all) {
            std::string text;
            if (!ReadFile(f, text)) {
                continue;
            }
            const std::string low = Lower(text);
            for (const char* name : kLapackRoutineNames) {
                if (low.find(name) != std::string::npos) {
                    ++routineHits;
                }
            }
        }
        c.Check(routineHits == 0, "锚点 29：源文件不含成熟库的稠密 LA 例程名（自研最小闭包）");
    }

    return c.Report("LinalgStructure");
}
