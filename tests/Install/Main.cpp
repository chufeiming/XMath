/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Main.cpp
 *  模块:   install（下游消费样例）
 *  职责:   以**下游工程**的身份调用本仓公共 API，验证"装出来的包真的能用"
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **这个可执行文件存在的唯一理由 = 堵住"装上了但不能用"这类假绿**。
 *      只检查"安装目录里有头文件、有 .a、有 XMathConfig.cmake"是不够的：
 *      头文件可能与库不同版本、导入目标名可能对不上、库可能压根没链接上
 *      （⇒ 链接期 undefined reference）、结构体布局可能与库不一致。
 *      ⇒ 这里**真的链接、真的跑**，并把三处读数对上：
 *        ① 运行期版本（XmVersion_Ask）== 编译期头文件宏（XM_VERSION_*）
 *           —— 不一致 ⇒ 装出来的头与装出来的库不是同一份构建；
 *        ② XmVersion_AskBuild 的版本化结构体契约（structSize）成立
 *           —— 装出来的头里的结构体布局与库里实现的一致；
 *        ③ ABI 版本号可读出且非零。
 *
 *      **为什么选版本接口而不是别的 API**：它无副作用、纯查表、无分配，
 *      且是本仓**唯一**"头与库必须同源"的天然探针（Version.cpp 的实现直接
 *      取头里的宏 ⇒ 头与库一旦错配，版本号立刻对不上）。
 *------------------------------------------------------------------------------
 *  依赖:   XMath/Core/Version.h（装出来的公共头）
 *  导出:   xmath_install_consumer（可执行文件）
 *  不变量: ① 运行期版本三元组恒等于编译期 XM_VERSION_* 宏；
 *          ② XmVersion_AskBuild 必返回 XM_OK；
 *          ③ ABI 版本号必非零
 *  线程:   单线程（一次性探针）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-23  rev1  初版（M4-④ 下游消费样例）
 *============================================================================*/

#include "XMath/Core/Version.h"

#include <cstdio>

int main()
{
    int32_t major = 0;
    int32_t minor = 0;
    int32_t patch = 0;
    XmVersion_Ask(&major, &minor, &patch);

    /* ① 运行期版本 vs 编译期头文件宏：头与库不同源时此处必然不等 */
    if (major != XM_VERSION_MAJOR || minor != XM_VERSION_MINOR ||
        patch != XM_VERSION_PATCH) {
        std::printf("XMathInstallConsumer: FAIL 头与库不同源："
                    "运行期 %d.%d.%d / 头文件 %d.%d.%d\n",
                    static_cast<int>(major), static_cast<int>(minor),
                    static_cast<int>(patch),
                    static_cast<int>(XM_VERSION_MAJOR),
                    static_cast<int>(XM_VERSION_MINOR),
                    static_cast<int>(XM_VERSION_PATCH));
        return 1;
    }

    /* ② 版本化结构体契约：structSize 须与装出来的头一致，否则库会拒收 */
    XmBuildInfo info = {};
    info.structSize = static_cast<int32_t>(sizeof(XmBuildInfo));
    const XmStatus status = XmVersion_AskBuild(&info);
    if (status != XM_OK) {
        std::printf("XMathInstallConsumer: FAIL XmVersion_AskBuild 返回 %d\n",
                    static_cast<int>(status));
        return 2;
    }
    if (info.abiVersion == 0) {
        std::printf("XMathInstallConsumer: FAIL ABI 版本号为 0（构建标识未随包安装）\n");
        return 3;
    }

    std::printf("XMathInstallConsumer: OK version=%d.%d.%d abi=%d buildType=%s\n",
                static_cast<int>(major), static_cast<int>(minor),
                static_cast<int>(patch), static_cast<int>(info.abiVersion),
                info.buildType != nullptr ? info.buildType : "(null)");
    return 0;
}
