/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Csprng.cpp
 *  模块:   stats（L8 随机数与统计） / security（操作系统 CSPRNG 入口）
 *  职责:   `XmStats_CsprngFill`：从操作系统 CSPRNG 取不可预测字节
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **本层不自己实现密码学**（12 篇 §4.6 / 00 篇 §1.3）：自研密码学是本库
 *      明确不做的事 ⇒ 这里只做"调用 OS 的 CSPRNG"这一件事：Linux/macOS 用
 *      `getrandom(2)`（不可用时回退 `/dev/urandom`），Windows 用
 *      `BCryptGenRandom`。
 *
 *      **文件与命名分离是硬纪律**（12 篇 §4.6 的三条可机械检查）：本文件位于
 *      `src/Stats/Security/`，与 `src/Stats/Generator/` 目录物理分开；入口名为
 *      `XmStats_CsprngFill`（**不叫** `XmStats_Random`）；**不提供**"取 CSPRNG
 *      的种子再喂给 PCG"这种便利路径 ⇒ 目录树即文档。
 *
 *      **不可复现、不可复现、不可复现**（12 篇 §4.6 连写三次以示强调）：两次
 *      调用给出不同的内容 ⇒ 本函数**不可用于任何需要可复现的场景**；需要
 *      复现时，调用方必须把取到的根种子**自行记录**（写日志 / 存盘），
 *      再用 `XmStats_BitGenSeed` 播种。
 *
 *      **失败时缓冲内容未定义**（12 篇 §5 的事务性条款）：失败路径不保证缓冲
 *      的任何字节，但**缓冲长度不变** ⇒ 调用方必须按返回码决定是否使用。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、stats/generator
 *  导出:   XmStats_CsprngFill
 *  不变量: ① 成功时缓冲的 nBytes 个字节全部来自 OS CSPRNG；
 *          ② 本入口不播种任何 PRNG（播种是 `XmStats_BitGenSeed` 的事）
 *  线程:   confined（无共享状态；只调用系统 API）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W8-L8a：L8 的 OS CSPRNG 入口）
 *============================================================================*/
#include "XMath/Stats/Generator.h"

#include <cstddef>
#include <cstdint>

#if defined(_WIN32)
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#  include <bcrypt.h>
#elif defined(__linux__) || defined(__unix__) || defined(__APPLE__)
#  include <cerrno>
#  include <fcntl.h>
#  include <sys/random.h>
#  include <unistd.h>
#endif

namespace {

#if defined(_WIN32)

/// Windows 平台的取熵实现（BCryptGenRandom）
/// @param[in] buf    目标缓冲
/// @param[in] nBytes 字节数
/// @return true 表示全部取到
bool PlatformFill(void* buf, size_t nBytes)
{
    auto* p = static_cast<uint8_t*>(buf);
    size_t done = 0U;
    while (done < nBytes) {
        const size_t chunk = (nBytes - done > 0x10000UL) ? 0x10000UL : (nBytes - done);
        const NTSTATUS st = BCryptGenRandom(nullptr, p + done,
                                            static_cast<ULONG>(chunk),
                                            BCRYPT_USE_SYSTEM_PREFERRED_RNG);
        if (st != 0) {
            return false;
        }
        done += chunk;
    }
    return true;
}

#elif defined(__linux__) || defined(__unix__) || defined(__APPLE__)

/// POSIX 平台的取熵实现：优先 `getrandom(2)`，不可用时回退 `/dev/urandom`
/// @param[in] buf    目标缓冲
/// @param[in] nBytes 字节数
/// @return true 表示全部取到
bool PlatformFill(void* buf, size_t nBytes)
{
    auto* p = static_cast<uint8_t*>(buf);
    size_t done = 0U;
#if defined(__linux__)
    while (done < nBytes) {
        const ssize_t n = ::getrandom(p + done, nBytes - done, 0);
        if (n < 0) {
            if (errno == EINTR) {
                continue;
            }
            break;  ///< getrandom 不可用 ⇒ 走 /dev/urandom 回退
        }
        done += static_cast<size_t>(n);
    }
    if (done == nBytes) {
        return true;
    }
#endif
    const int fd = ::open("/dev/urandom", O_RDONLY);
    if (fd < 0) {
        return false;
    }
    bool ok = true;
    while (done < nBytes) {
        const ssize_t n = ::read(fd, p + done, nBytes - done);
        if (n <= 0) {
            if ((n < 0) && (errno == EINTR)) {
                continue;
            }
            ok = false;
            break;
        }
        done += static_cast<size_t>(n);
    }
    ::close(fd);
    return ok;
}

#else

/// 未知平台：没有可用的 OS CSPRNG 入口
bool PlatformFill(void* buf, size_t nBytes)
{
    (void)buf;
    (void)nBytes;
    return false;
}

#endif

} /* namespace */

extern "C" XmStatus XmStats_CsprngFill(void* buf, size_t nBytes)
{
    if ((buf == nullptr) && (nBytes > 0U)) {
        return XM_BAD_PARAM;
    }
    if (nBytes == 0U) {
        return XM_OK;
    }
    if (!PlatformFill(buf, nBytes)) {
        /* 失败时缓冲内容未定义、长度不变（12 篇 §5 的事务性条款） */
        return XM_UNSUPPORTED;
    }
    return XM_OK;
}
