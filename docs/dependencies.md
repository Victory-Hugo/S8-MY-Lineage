# 版本与依赖

🧬MY-Lineage 0.2.1，Linux x86-64。本次离线构建采用 GCC 13.3.0、CMake 3.28.3、C++20、Boost 1.83 头文件、HTSlib 1.24、zlib 1.3、OpenSSL 3.0.13 和 nlohmann/json 3.12.0。发行二进制使用 Release 优化和 x86 POPCNT。CMake 默认编译不要求 POPCNT。

| 组成 | 版本与许可 |
|---|---|
| Delphy MP | Broad Institute `750f0024c0a0695be01995117794575b41f520f9`，MIT |
| cppcoro | 随上述抽取版固定，MIT |
| Abseil | `8c495b5bbd54adeb7d82205c26830f76e50773b3`，Apache 2.0 |
| HTSlib | 1.24 静态链接，MIT/Expat 与 CRAM 的 Modified BSD |
| Boost | 1.83 头文件，BSL-1.0 |
| nlohmann/json | 3.12.0 头文件，MIT |

上游修改及可重建的原始对照见 [接入说明](delphy.md)。除原有确定性补丁，生产副本的 Abseil `absl/container/internal/raw_hash_set.h` 在 GCC 地址消毒器构建中将一处本地策略函数表的 `static constexpr` 改为 `static const`。GCC 13 联用 ASan 与 UBSan 时无法在常量表达式中比较插桩后的函数指针。表值和行为保持相同，Release 不进入该分支。Abseil 的外部下载和自测均关闭。

捆绑的 Delphy 和 Abseil 固定为静态链接，即使顶层指定 `-DBUILD_SHARED_LIBS=ON`，安装后也无需寻找系统同名 Abseil 动态库。终端界面使用 C++ 和 Linux 终端接口，运行时无需额外的绘图库。启用测试时，`ui_test` 使用系统 `<pty.h>` 和 `libutil` 创建伪终端。

## 本次二进制的动态依赖

| SONAME | 本机版本 |
|---|---|
| libbz2.so.1.0 | 1.0.8 |
| liblzma.so.5 | 5.4.5 |
| libdeflate.so.0 | 1.19 |
| libz.so.1 | 1.3 |
| libcrypto.so.3 | 3.0.13 |
| libstdc++.so.6、libgcc_s.so.1 | 14.2.0，最高需要 GLIBCXX_3.4.32 |
| libc.so.6、libm.so.6、ld-linux-x86-64.so.2 | glibc 2.39，最高需要 GLIBC_2.38 |

动态库由目标系统提供。二进制包没有绑定构建机的库目录。用 `ldd bin/🧬MY-Lineage` 检查本机解析情况。源码构建可以链接另一兼容版本的 HTSlib，实际版本写入 `run.json`。许可证原文与核心修订号在源码的 `licenses` 或安装树的 `share/my-lineage/licenses` 中。
