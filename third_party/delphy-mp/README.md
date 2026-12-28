# Delphy MP

这是从 Broad Institute Delphy 提取的单线程无根树初始化程序。核心算法来自 `upstream/utree.cpp`，`main.cpp` 按原始 `build_initial_phylo_tree` 的顺序运行逐条插入、最多 5 轮近邻优先重建和 SPR。读取 FASTA 时不检查采样日期。保留原版共识碱基、缺失状态、重建接受条件、随机数引擎与内部校验。程序在定根前结束，完全不运行时间推断或 MCMC。

## 使用源码包

在解压后的目录中运行以下命令。需要 CMake 3.20 以上、支持 C++20 的编译器和 Boost 头文件。本次使用 Linux、GCC 13 和 CMake 3.28。源码包已包含 Delphy 使用的 cppcoro 头文件与打过原版补丁的 Abseil，可离线构建。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 8 --target delphy-mp
./build/delphy-mp --msa input.fa --out topology.nwk --seed 20261226
```

输入为已对齐、未压缩、至少三条序列的 FASTA。每个标题去除前后空白后作为完整 ID，要求非空且唯一。建议使用 ACGT 和 N。缺口和模糊碱基按 Delphy 规则处理。输出为不含枝长的二叉 Newick，显示根仅为序列化使用，无祖先方向含义。遇到同分候选时可以得到不同的二分支。标准输出为 JSON，包含样本数、位点数、各阶段秒数和三阶段的突变记录数。整个命令的耗时还需包括文件读写、进程启动和退出。

## 来源

固定提交见 `upstream/REVISION`。从原始仓库中抽取建树和校验部分，移除不需要的日期、输出和采样实现。Delphy 的 MIT 许可见 `upstream/LICENSE`，cppcoro 的 MIT 许可见 `LICENSE.cppcoro`，Abseil 的 Apache 2.0 许可见 `abseil-cpp/LICENSE`。Abseil 应用了 Delphy 自带的 `upstream/abseil-deterministic-hash-iteration.patch`。
