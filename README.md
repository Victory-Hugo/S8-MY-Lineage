# 🧬MY-Lineage 0.2.4

🧬MY-Lineage 将一份已对齐的 FASTA 或单一 contig 的联合 VCF 转成两棵无支长 Newick 树。主树在旧约束允许的范围内充分解析，折叠树从主树收缩缺少局部优势的内边。可用旧树增样，输入矩阵须同时包含全部旧样本和新增样本。

**0.2.4 改进旧树增样的接入位置。** 旧版在骨架较宽时会过早停止查找，新样本可能整群接错，结果还随输入顺序大幅变化。用 `-g` 增样时请加 `--search adaptive` 或 `thorough`，默认的 `fast` 仍保留旧做法。原理、实测和复核方法见 [旧树增样](docs/insertion.md)。

**0.2.3 修复诊断判定。** 参考分组忽略部分样本后，按剩余有效成员集合判断归属是否唯一。重复变化异常只统计屏蔽单个观测后额外步数下降的位点。固定树复核的样本来源标记为 `audit`。

**0.2.2 新增[位点、样本和分支证据](docs/evidence.md)。** 用 `--evidence` 生成逐位点分差、重复变化提示、样本异常和分支稳定性表。`--groups` 可选，适用于任意命名的参考分组。`--audit-tree` 可以直接检查已有树。所有诊断均保留输入的样本和位点，不参与建树选择。

**0.2.1 加强了对局部冲突的搜索。** 用 `--search adaptive --diagnostics` 查找多列共同支持的样本集合，查看备选树、接入位置变化和逐位点分差。用 `--search thorough` 进一步检查小树和难以优化的局部结构。两种模式只接受能在原始保留列上严格降低全树简约步数的更新。默认仍为 `fast`。详见 [搜索模式和候选树比较](docs/search.md)。

每次只分析一个标记。chrY、mtDNA 分开运行同一个命令。程序不推断标记类型，不做上游质控、拼接、定年或支持概率估计。适合已经确定每个位置单一碱基或未知状态的输入。

直接运行 `🧬MY-Lineage` 或 `🧬MY-Lineage --help` 查看中英文分组帮助、参数和示例。下图来自合成数据的终端输出。另见 [完整帮助页](docs/help.png) 和 [完成时的结果摘要](docs/terminal.png)。

命令名包含开头的 🧬，中间没有空格，大小写须一致。可执行文件、Linux `top` 默认的 COMMAND 列及 `run.json` 的 `program` 字段都使用 `🧬MY-Lineage`。使用 UTF-8 终端和能显示该符号的字体可完整显示名称。

![🧬MY-Lineage 终端显示当前搜索轮次、区域进度和 MP 步数](docs/progress.png)

## 使用 Linux 二进制包

在分发目录校验后解压。所附 x86-64 可执行文件使用 POPCNT，需 glibc 2.38 或更新版本、支持 GLIBCXX_3.4.32 的 libstdc++ 及下文列出的动态库。可在 Ubuntu 24.04 同类环境直接使用。

```bash
sha256sum -c SHA256SUMS
tar -xzf MY-Lineage-0.2.4-linux-x86_64.tar.gz
cd MY-Lineage-0.2.4-linux-x86_64
export PATH="$PWD/bin:$PATH"
🧬MY-Lineage --version
ldd bin/🧬MY-Lineage
examples=share/my-lineage/examples
🧬MY-Lineage -i "$examples/paired.fa" -o runs/example
🧬MY-Lineage -i "$examples/paired.vcf" -g "$examples/quartet.nwk" -o runs/extended
```

这两个例子使用同一份人工观测。第一个从头建树，第二个要求四个旧样本保留原来的二分。重复运行请使用新的输出目录。只下载了一个压缩包时，可用对应的 `.sha256` 文件代替总清单。

二进制包已静态链接 HTSlib、Delphy MP 及其 Abseil 依赖。运行时使用 `libbz2.so.1.0`、`liblzma.so.5`、`libdeflate.so.0`、`libz.so.1`、`libcrypto.so.3`、`libstdc++.so.6`、`libm.so.6`、`libgcc_s.so.1`、`libc.so.6` 和 Linux 动态加载器。环境不兼容时请从源码编译。

## 从源码构建

需 Linux、支持 C++20 的编译器、CMake ≥ 3.20、Boost 头文件、HTSlib、OpenSSL Crypto 和 zlib 开发文件。Delphy、cppcoro、Abseil 和 nlohmann/json 随源码提供。无需安装脚本语言、数据库或外部建树程序。以下命令在源码根目录运行。

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
cmake --install build --prefix "$PWD/stage"
export PATH="$PWD/stage/bin:$PATH"
🧬MY-Lineage --help
```

默认链接动态 HTSlib。安装在自定义前缀时可加 `-DHTS_ROOT=/path/to/prefix`。静态链接可选 `-DMY_STATIC_HTS=ON`，需要带 zlib、bzip2、liblzma、libdeflate 和插件支持的 libhts.a，以及相应库的开发文件。其他静态构建的附加依赖可能不同。x86 处理器有 POPCNT 时可用 `-DMY_POPCNT=ON`。更改环境前缀时请使用新的构建目录。

## 自己的数据

```bash
🧬MY-Lineage -i cohort.fa.gz -o runs/one
🧬MY-Lineage -i cohort.vcf.gz -o runs/two -t 4 --seed 20261226
🧬MY-Lineage -i cohort.vcf.gz -o runs/compare -t 4 --search adaptive --diagnostics
🧬MY-Lineage -i full.vcf.gz -g previous.nwk --search adaptive -o runs/three
🧬MY-Lineage -i full.fa -g previous.nwk --search adaptive --backbone-mode exact --outgroup S001 -o runs/four
```

| 参数 | 用法 |
|---|---|
| `-i, --input` | 必填。本地文件按解压后内容识别，支持纯文本、gzip、BGZF，不需要索引 |
| `-o, --out-dir` | 必填。新目录或空目录。拒绝当前工作目录、非空目录和指向目录的符号链接 |
| `-g, --backbone` | 可选。单棵旧 Newick。叶名与全部输入样本精确匹配。也可保持原叶集重新评估 |
| `--backbone-mode` | 仅与 `-g` 同用。默认 `refine` 允许细化旧多叉。 `exact` 禁止引入额外的旧叶划分 |
| `--search` | `fast` 复现 0.1.0，`adaptive` 自动局部搜索，并在增样时扩大接入位置的查找范围，`thorough` 完成自适应搜索后继续深化。默认 `fast` |
| `--evidence` | 在 evidence/ 中生成 5 张诊断表，适用于 FASTA 和单 contig VCF |
| `--groups FILE` | 导入分组 TSV，自动启用证据并增加 4 张对照表 |
| `--audit-tree FILE` | 固定已有 Newick 主树复核，自动启用证据，要求叶名与输入完全一致 |
| `--diagnostics` | 额外保存区域表、敏感性表、备选树差异表和至多三组完整备选树 |
| `--outgroup` | 现有叶名。只改变显示根，所有评分及边 ID 仍按无根树定义 |
| `-t, --threads` | 正整数，默认 1。限制同时工作的线程总数。位点块和独立起点可并行，单个 Delphy 建树过程大部分串行 |
| `--seed` | 0 至 4294967295 的十进制整数，默认 20261226。复现实验需同时固定构建和输入顺序 |
| `--no-progress` | 取消进度行，保留运行参数、阶段分数、警告、错误与结果摘要 |
| `-q, --quiet` | 运行时仅显示错误，保留原有退出码 |
| `-h, --help`、`-V, --version` | 显示帮助或版本及 Delphy 核心修订号 |

路径或样本名以短横线开头时，用等号明确指定参数值，例如 `--out-dir=--quiet`、`--outgroup=-q`。相对路径也可写成 `-o ./--quiet`。直接写 `-o --quiet` 会报缺少目录，不会创建文件夹。

至少需要三个样本。FASTA 标题去掉两端空格后整行作为 ID，保留内部空格及下划线。重复 ID、全未知样本、错长和非法字符会报错。相同序列保留全部 ID。VCF 按 FORMAT 定位 GT，保留 PASS 或点且所有等位均为单碱基 A、C、G、T 的记录。单倍体和完整同型可确定。杂合、部分及全部缺失、FASTA 模糊码与缺口都按未知处理。不会补齐 VCF 未列出的位置。详见 [输入与跳过原因](docs/input.md)。

## 看进度

七个步骤依次是读入、建立初树或增样、重排、SPR、NNI 与局部搜索、折叠、写入和回读。前缀 `2/7` 表示所在步骤，百分比和预计剩余时间只针对行中注明的当前操作。

- `READ` 按文件字节计数，压缩文件使用压缩后大小。FASTA 第二遍 `ENCODE` 按样本计数，`SHA256` 表示文件摘要校验。
- `GUIDE` 显示从头建树的样本数。增样时，`RESTORE` 显示旧树恢复的位点数，`INSERT` 只计新样本，`REUSE` 表示沿用现有叶集。
- `#2` 表示第 2 轮。搜索可能提前收敛，未知总量时显示动态指示符和实际尝试次数。重排结束显示尝试的轮数，`run.json` 的 `reorder_rounds` 只计采纳的轮数。`skip` 表示无需执行该步。
- `LOCAL` 在第 5 步显示候选区域或跨区剪枝进度。宽屏窗口还会显示当前 MP 和累计降分 `gain`。
- `VERIFY` 复核已写入的结果，所有结果文件都通过复核并提交后才显示 `DONE`。最终摘要列出 MP 分数、折叠后保留的内边，以及仍能降分的合法 NNI 交换数。

进度与诊断写入标准错误。普通终端单行刷新，窗口变窄时优先保留步骤和完成状态。重定向或 `TERM=dumb` 时每步只记一条纯文本结果。非 UTF-8 环境使用英文和 ASCII 进度条。非空 `NO_COLOR` 关闭颜色，仍可看到进度。可只为一次命令临时启用终端配色。

```bash
env -u NO_COLOR 🧬MY-Lineage --help
🧬MY-Lineage -i cohort.fa.gz -o runs/batch --no-progress 2>batch.log
🧬MY-Lineage -i cohort.fa.gz -o runs/quiet -q
```

## 读结果

| 文件 | 如何使用 |
|---|---|
| `primary.nwk` | 主拓扑。除精确保留旧多叉外为全二叉树 |
| `collapsed.nwk` | 一次性收缩主树得到，保留有局部优势的分支及每组旧划分至少一个代表 |
| `edges.tsv` | 每条主树内边的候选分数差、合法性、约束来源和折叠后的序号 |
| `constraints.tsv` | 每条必需旧划分对应的主树及保留边，含同分与冲突统计，以及划分两侧的新增样本数。无旧树时仅表头 |
| `samples.tsv` | 输入顺序、角色、已知和未知数、同型组、两棵树的规范 DFS 序号 |
| `run.json` | 参数、文件摘要、完整 MP 分数、移动及折叠统计、计时、内存和回读结果 |

开启 `--diagnostics` 后，先看 `alternatives.tsv`。`delta` 为备选树相对主树多用的步数，`negative` 为依然可以改进的合法 NNI 交换数。按表中的相对路径打开 `alternatives/` 下的树，与 `primary.nwk` 对照。`sensitivity.tsv` 中同一备选编号的 `placement` 行列出受影响样本，`site_delta` 行列出造成分差的位点。`regions.tsv` 给出起点、区域成员、降分和停止原因。缺失或密集变化提示需要复查，不能据此认定位点有误。

用 `edges.tsv` 的 `lo..hi` 选取 `primary_dfs_rank` 在闭区间内的叶，即得该边不含最小 ID 的一侧。所有序号从 1 开始。二叉边的两列差值为替代拓扑得分减当前得分。正值表示替代更费步，零表示同分，负值表示替代更优。高阶边汇总所有不同的相邻分量互换。没有合法候选时 `gap_legal` 为 NA。

`gap_raw` 取全部候选的最小差值，包含被旧树禁止的交换。负值且无法合法改善标为 `conflict`。受约束强制保留的代表标为 `protected=1`。这类边可以同分或冲突。局部优势不能解释为支持概率。当 `run.json` 中 `search.bound_reached` 为真时，当前步数已达到可证明的下界。穷尽整树合法拓扑的记录见 `search.neighborhoods.whole_tree_exhausted` 或 `search.branch_and_bound.whole_tree_exhausted`。其他情况下，启发式搜索可能错过全局最优。即使步数最优，也可能有多棵同分树。

下批增样若只想延续有证据和必须保留的划分，可将 `collapsed.nwk` 传给 `-g` 并使用默认模式。若要求连主树上的同分二分也保持不变，请传入 `primary.nwk`。旧树为二叉时两种模式的投影条件相同。

## 失败与复核

诊断写入标准错误。成功返回 0，参数或数据错误 2，旧树约束或叶映射错误 3，内部计算或输出复核失败 4，文件系统或资源错误 5。两树和旁表通过回读检查后才整体重命名到目标目录。强制终止可能留下以 `.my-lineage.incomplete.` 开头的临时目录，不应把它当作结果。

[开发与验收](docs/development.md) 说明内部算法、测试和复现命令。[Delphy 接入](docs/delphy.md) 记录固定版本及修改。第三方许可见源码包的 `licenses` 或安装后的 `share/my-lineage/licenses`。
