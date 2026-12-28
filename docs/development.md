# 🧬MY-Lineage 开发与复核

本页说明 v0.2.4 的实现、保证与命令。命令均从源码根目录启动。正式程序只读本次输入、可选参考分组及指定的树，并复核自身输出。交接包的真值仅供独立验收程序使用。

## 一次运行的边界

`src/main.cpp` 解析参数，`src/output.cpp` 驱动一次完整搜索。主树以全样本上的四状态最简约步数为目标。折叠树从同一主树产生。内部用无向邻接表表示树，每条边在两端各有一个相邻句柄。编号小于最终叶数 N 的槽位只给样本，部分旧树和新样本可交错存放。每次改动邻接升高版本。所有评分块局限在当前快照内，下一次提交后全量重建。

FASTA 和 VCF 的共同表示见 [输入与稀疏编码](input.md)。原始样本表和列坐标都保留，完整缺失掩码参与同型判断。内部参考按全体已知观测决定。没有样本合并、两两距离矩阵或传递给其他程序的中间 FASTA。Delphy 的适配及部分树回溯见 [核心接入](delphy.md)。

## 终端显示

`src/ui.cpp` 分别探测标准输出和标准错误的终端能力。帮助与版本写入标准输出，建树进度、摘要、警告和错误只写入标准错误。设置非空 `NO_COLOR` 时用粗细线区分完成部分和剩余部分。非 UTF-8 环境回退到 ASCII。窗口宽度由每帧的 `TIOCGWINSZ` 获取，右侧保留一列避免自动折行。普通文本日志仅报告阶段结束或跳过。

`include/mylineage/progress.hpp` 定义可选的进度观察者。读入复用 HTSlib 底层字节位置、FASTA 复读的样本数和已有摘要计算的字节数。解压器可以预读，因此完成百分比在校验结束前不显示 100%。旧树恢复和新增样本插入分开计时。SPR 以实际尝试计数，NNI 逐轮报告交换提案和需要重新评分的有效位点。并行工作线程仅在完成一个位点块后累加其实际列数，去掉末尾填充。调用线程负责输出，不增加显示线程或数据扫描。

普通帧间隔至少 125 毫秒。阶段开始和完成立即显示，短子步骤合并刷新。已知总量、完成至少两项且达到 1%、已运行至少 0.25 秒时才按当前平均速率估计该操作的剩余时间。窗口不足时省略部分字段。文件写入、回读、未知总量和提前收敛的搜索不估计整步剩余时间。只有目录重命名成功后，最后一行才会标记为完成。出错时清除当前动态行并保留原退出码。中断时保留 SIGINT 的退出语义。

## 树与旧叶投影

`src/tree.cpp` 使用显式栈处理含引号的叶名、嵌套方括号注释、内部标签与有限数值支长。写出时给含下划线的叶名加单引号，以免其他阅读器将其解释为空格。仅存无根拓扑。二度显示根在导入时压缩。默认从最小叶名相邻的内部节点写出。定外群时在该叶的末端边加显示根。旁表始终独立采用最小 ID 的 UTF-8 字节序锚叶，按子分量最小 ID 排序，叶序及内边后序从 1 开始。

令旧树有 m 叶、q 条内边。以旧锚叶定向后，旧边的不含锚一侧在旧 DFS 序上为闭区间。`src/constraint.cpp` 对全树后序汇总每侧的旧叶数 k 及最小、最大旧序号。仅检查 2 ≤ k ≤ m−2 的边。若最大值减最小值加一等于 k，以两个端点组成的完整整数键查表。命中旧边即累加代表数。计算额外投影时仅计含至少两个旧叶子分量的链底端点，避免在同一投影路径上重复计数。

- `refine` 保留全部旧划分，按规范顺序成对合并未解析的旧分支，允许重新优化这种自由细化。主树有 N−3 条内边。
- `exact` 保留旧高阶节点，评分时所有相邻分量都参与计算。主树必须有 N−m+q 条内边。两树的旧投影都不能增加或丢失划分。
- 旧树仅三叶时没有非平凡划分。三叶仍须出现在输入中。不存在旧树时，JSON 中旧投影专属字段及 `n_new` 为 null。

初始化、完成插入、SPR、NNI、折叠和回读时均有检查。全树对子集的同一投影算法也用于判断折叠树是否引入了新边。生产版的投影检查只需与节点数成线性关系的空间。验收工具单独构造完整位集。

## 计分和合法 NNI

对各列求和，每条边发生替换时加一步。未知可取四种状态。若已知状态中至多一种出现两次或更多，令所有内部节点取该状态或任一出现过的状态即可达到下界。该列恒定贡献为已知状态种数减一，最小为零。只在全体输入上分离这部分，按 `constant_offset` 计入每个阶段。部分树评分仅跳过全体恒定列或全未知列。当前版本所有其余列权重为 1，重复列逐列计分。

`src/score.cpp` 以 64 位字平行存放四种状态的可取集合。单位代价下，每个分量传递最优状态集合和最低代价就足够。二叉合并有交取交，无交取并并加一步。一般节点统计邻接分量对各状态的票数。若共 k 个分量，最高票为 h，则父节点可在得 h 票的状态中选择，局部代价为 k−h。对每个出方向扣掉接收侧的一票集合。两端的最优集合无交时中心边再加一步。

单工作区每块最多 64 个字，共 4,096 列。程序按节点数、方向数和线程上限估算不超过 256 MiB 的方向消息预算，最少容纳一个字。此预算不包含输入、图、候选或运行库。工作线程取用户上限、有效位点字数、内存限额及内部上限 32 中的最小值。调用线程也计算一个分片。每个分片独立累加，再按固定次序归并。叶数和列数受有符号 32 位索引限制，完整树任意一列至多 N−1 步，累加及有符号差值在 64 位范围内。

`src/nni.cpp` 把含全局锚叶的一侧记为 AB，另一侧为 CD。按每个分量最小 ID 排序。两列替代对应 AC|BD、AD|BC。每列先算三个配对的代价，所有列累加后才取最小差值。四个分量全含旧叶且当前中心投影为必需划分时，两种替代均被禁止。存在纯新分量时不会改变旧拓扑。原始分数始终计算。高阶边两侧各选一个非中心分量交换，互补交换只有在两侧各两分量时才会产生相同划分。高阶路径的单独两列写 NA。

高阶边也只改变中心划分。预先统计两端各有几个分量含旧叶，再按交换的两个分量增减计数。若任一侧至多一个分量含旧叶，该划分平凡或另有代表。结合当前必需划分的代表数，逐个交换可在常数时间内判定是否合法。严格模式且全为旧叶时，所有非平凡交换都被禁止。候选依旧全部计入，保留原始差值、冲突和保护信息。

高阶边的候选总数超过 262,144 时，按批评分，每批至多保存 262,144 个代表。同一侧的叶分量只有在完整变异向量、缺失区间和新旧身份都相同时才共用分数与合法性。内部子树各自单独计算。两个分组的大小相乘得到该代表的交换数，首次出现的规范序号用于处理平局。总数、合法数、负差值数和原始序号均按 64 位整数保存，并逐边核对计数是否等于两端非中心分量数的乘积。所有样本 ID 仍分别保留在树中。

只需要分数或差值时，二等位列可以映射到两种状态。若有效列全部为二等位，直接用两套位掩码。如果其中至少 256 列且超过半数为二等位，则分两批处理。需要恢复具体祖先碱基时仍使用四状态。对于二叉 NNI，某状态在至少三个分量中可取时三种配对同分。其余情况只需比较哪种配对的两对集合各自有交集。高阶 NNI 按交换双方的集合缓存当列差值。线程间另有 128 MiB 差值向量预算，至少保留一个完整向量。

每一轮取所有合法候选中差值最负者，再按规范边序和候选序打平。一次提交一个严格降分移动。下轮用新版本重算全树和所有方向，核对实际总分。最终整轮没有合法负值才停止。代码还在读回主树后另做一次独立于原缓存的复扫。 `nni.legal_negative_final` 和 `blocked_negative_final` 数的是替代方案，`positive/tie/conflict/untested` 数的是边。`nni.moves` 中的边号按该次提交前的树解释。

## 受约束 SPR

`src/spr.cpp` 的剪枝方向从被剪分量 X 指向剪口 p。若 p 原为三度，压缩剩余二度点，原两边并为一条回退边。从该回退边向残树两侧遍历，排除原接点与被剪分量。在真实高阶剪口，删除一个分量后剪口仍至少三度，在残树边上再插入接点会多出一条内边，违反严格模式的最大解析度。

**按路径更新合法性。** 记残树所有旧叶为 R。以原剪口朝外定向，某节点 u 的下方旧叶为 S(u)。把接点从进入 u 的边移到前往子节点 v 的边，只会失去 S(u) 这一侧，并新增 R 去掉 S(v) 的一侧，另一侧始终包含 X。预先用后序及兄弟前后缀汇总旧叶数和区间，分别得到子树及残树补集。遍历时减少和增加相应投影的代表数，返回时反向恢复。由此能检查不同路径上的自由细化，且不会误删重复代表。每个固定剪枝的全部不同目的边都被检查。

**给目的边计分。** 临时分开两个分量，各自重新计算最小代价。若残树一条边两侧的最优状态集合为 A、B，拆分点的可取集合为有交取交、无交取并。与 X 的入口消息不相交时额外一步。这给出每个合法重接的完整 MP 分数。选择最优合法重接之前已经排除不合法位置，原接点作为回退基线。只在临时副本通过结构、旧约束、解析度和整树分数复核后替换当前树。拒绝时原树及版本保持不动。

剪枝池对全新、单旧、全旧多叶、新旧混合四类分开打乱后轮流取样。小树 N ≤ 32 至多尝试 30N 个方向，大树预算为整数 50000/N 夹在 12 到 192 之间。提交后重建剪枝池。若已达到每列已知状态种数给出的全局下界，最多检查四个方向的合法性，跳过确定不可能改善的分数计算。独立于此预算，最后仍穷尽合法 NNI。

`spr.unit` 在增样时为 destination，记录实际枚举的目的边。另列剪枝次数、已评分和由下界排除的候选数。 `attempted_with_old` 指被剪侧包含旧叶的目的边数。无约束时上游统计单位为 prune。Release 记录有限数量的代表性提交。Debug 还保留受约束剪接的逐候选记录。见证中的节点编号仅对应移动当时的内存快照。`adaptive` 和 `thorough` 增样时，整树稀疏 SPR 单列在 `spr.sparse_rounds`，不计入上述次数。插入流程与复核命令见 [旧树增样](insertion.md)。

## 自适应搜索与敏感性分析

查看 [局部搜索和候选树比较](search.md) 了解模式预算、评分边界、诊断口径及表格字段。局部搜索位于首轮精确 NNI 收敛与折叠之间。三种模式共用旧版建树流程。局部阶段的操作计入 `search`，原有 `spr` 只包含首轮全局建树。初次 NNI 的结果是 `score.post_nni` 及 `search.baseline`。最终值是 `score.final`。`nni.full_passes` 和 `nni.moves` 累计正式树上的精确 NNI 迭代，不包含独立候选内部的 NNI。

| 模块 | 责任和校验 |
|---|---|
| `src/regions.cpp` | 双向计数、弱边连续长度、重复变化共同定位、跨轮同档去重、重新定位边界、种子派生。保留重子树的缺失计数直方图，轻子树按需重放。 |
| `src/carriers.cpp` | 以稀疏携带者列表找完全相同或仅多一个样本的集合。核对实际成员，组合移动时保持两侧各自的诱导拓扑。 |
| `src/conflicts.cpp` | 由观测到的四种组合和相互独立的变异路径证明额外步数。分组间不重复使用位点。 |
| `src/neighborhood.cpp`、`src/bounded.cpp` | 用外围最优集合给局部分量重新接线。小窗口列举全部二叉形状，较大窗口按逐叶插入做分支定界。 |
| `src/spr.cpp`、`src/tbr.cpp`、`src/addition.cpp` | 在独立副本上探索平分和多一步的移动，检查两侧同时移动的接回组合，按不同加样顺序逐个精确接入。 |
| `src/panel.cpp` | 从原始稀疏观测提取变量列，映射缺失区间和改变了共识的列，保留输入列号与坐标。 |
| `src/regional_graft.cpp` | 缓存外围状态，精确合并相同列，校准原位接回，批量评估接回边及局部双向剪枝。 |
| `src/refinement.cpp` | 调度独立起点、筛列对照与精确剪枝，固定归并次序，复核提交后的原始分数，重建 NNI 证据。 |
| `src/sensitivity.cpp`、`src/diagnostics.cpp` | 精确比对划分、样本相邻分量和逐列步数，识别同一内边上的短窗口变化，复核至多三组备选。 |

`search.history` 保存每个区域的成员键、目标信号、候选来源、种子、原始分数、划分重合数、剪枝数及停止原因。正式树的等分候选只用作搜索探索或诊断。备选树允许仍有合法负差值，使用独立的折叠入口，正式折叠入口始终拒绝未收敛证据。

`performance.nni_s` 只计第一次全局 NNI，`refinement_s` 包括区域搜索、之后的整树复扫及所需的诊断信号生成，备选树输出与回读分别计入 `write_s`、`verify_s`。并行起点不嵌套位点线程池。区域重建每批至多五个起点，对局部列数超过 100,000 或缺失调用超过 2,000,000 的区域降到两个。小树逐叶插入的独立任务至多六个并发。批次并发度受 `-t` 限制。用户线程数改变时不会改变起点的生成或复核次序。

## 折叠和输出

`src/collapse.cpp` 先冻结全部主树证据。保留所有原始差值为正的边。仍没有代表的旧划分组优先保留可评分且原始差值最大的边，并列时取边序最小者。只有该额外代表的 `protected` 为 1。按反向后序一次性收缩其余内边，以实际折叠树的后序计算 `collapsed_rank`。`representative_ids` 列出全部代表，`retained_ids` 是其中保留的部分。

输出父路径按文件系统解析，保留符号链接与后续 `..` 的实际语义。最终路径不能是符号链接或当前工作目录。程序在同级私有临时目录写入，回读两树、核对全部叶和规范拓扑、投影与从属关系、重建边证据和折叠结果，再逐字节核对旁表及 JSON。最后用目录重命名提交。计时以秒为单位。`through_spr_s` 从启动计至 SPR 完成，`total_s` 计至生成元数据前，外部墙钟还包含元数据、重命名、析构与进程开销。`threads` 是用户上限，`workers_peak` 是实际计算峰值。RSS 按 Linux 进程峰值 KiB 除以 1,024 记录。

## 复现与独立验收

先按 README 构建并安装到 `stage`。以下命令只使用人工材料，结果目录须为新路径。

```bash
export TMPDIR="$PWD/tmp"
mkdir -p "$TMPDIR" runs
bash MY-Lineage-handoff/tests/check.sh "$PWD/stage/bin/🧬MY-Lineage" "$PWD/runs/check-01"
build/contract MY-Lineage-handoff/tests runs/check-01
build/audit_score MY-Lineage-handoff/tests/mixed/all.fa.gz \
    runs/check-01/mixed-vcf/primary.nwk runs/check-01/mixed-vcf/edges.tsv
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=Debug -DMY_SANITIZE=ON -DBUILD_TESTING=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
    ctest --test-dir build-asan --output-on-failure
```

交接脚本故意打印换叶等反例的 FAIL 行，脚本检查其返回码后再报告整体结果。原始 `check_quartets` 与 `verify_topology` 均保留原貌。 `audit_score` 重新解码全量 FASTA 并检查二叉树两种候选的逐边结果。 `contract` 还检查两种格式、旧划分来源、合法差值及表间映射。这些程序均不链接产品库。小树测试在测试进程内直接操作候选，用独立的逐列四状态 Sankoff 动态规划和剪叶收缩法计算正确答案。

`output_oracle` 在独立进程中启动用户命令。240 个固定种子各在 `fast` 与 `adaptive` 下测 refine 和 exact，共 960 次运行，样本数为 3 至 12。核验器从两棵 Newick 重建完整叶集合，用标量四状态 Sankoff 求每个实际换枝后的整树分数。再按旧叶集合求交、消去平凡及重复划分，核对原始及合法差值、真实度数、旧投影分组、保护选择、折叠边映射和同型组。计数中的 `extension_old_moves` 只含实际有新增样本时提交的含旧叶移动。复跑已安装程序可用以下命令。

```bash
build/output_oracle "$PWD/stage/bin/🧬MY-Lineage" "$PWD/tmp/oracle"
```

| 任务 | 主要检查 |
|---|---|
| T01、T02 | `oracle_625`、`nni_test`、`audit_test`、`contract` |
| T03 至 T06 | `input_test`、`cli_test`、`delphy_test`、`nni_test` |
| T07 及受约束 SPR | `spr_test`、`nni_test`、`pipeline_test`、`output_oracle`，固定剪枝、每个合法重接集合与最终边证据 |
| T08、T09 | `cli_test`，含 UTF-8、外群、万叶梳状树及一线程和四线程重复 |
| T10 | 安装后 `check.sh`、`contract` 及 `audit_score`，分别用旧树和完整真值核对两份输出 |
| T11、T12 | `regional_graft_test` 逐位置对照独立 Sankoff，包括两种剪枝方向、外围柄、真实多叉、列重复和边界缓存失效 |
| T13、T14、T19 | `adaptive_oracle` 固定旧版陷阱树与分数，多起点改善及三模式单调性 |
| T15、T16 | `selection_test` 验证稀疏视图、缺失数、剪枝下界和已知位置的重复变化。`adaptive_oracle` 检查 10% 阈值、两种坐标和密集窗口 |
| T17、T18 | 约束多叉、精确投影、1/4/8/24 线程下所有拓扑和旁表逐字节一致 |
| T20、T21 | 备选树原始步数、投影、折叠、逐列差异、诊断开关一致性，模拟短写、中断及目标目录冲突 |

### 新搜索内核的数值验证

- `neighborhood_test` 用另一种逐叶插入方法列举 4 至 8 叶树，验证局部穷举、合法约束和分支定界。将允许多种状态的端点展开为四叶星形树，再用标量 Sankoff 核对最优分差。达到预算而未遍历完的窗口不得报告穷尽。
- `spr_test` 独立删边、收缩、接回，用标量 Sankoff 重算，比较双向 SPR 批量分差与 TBR 的全部合法组合。
- `selection_test` 在 8,192 叶树上放置多个竞争信号，检查次级区域是否入选、反向提名是否一致，以及已知划分能否恢复。另用小树直接遍历全部弱边路径，逐区核对最长连续长度。
- `adaptive_oracle` 通过正式命令检查冲突下界、全量 MP、多线程稳定性、备选和诊断。`nni_test` 同时验证并行位块、混合等位状态和候选树批量换枝。它还强制每批只有三个高阶交换代表，与逐项枚举比较，并检查万叶两相邻多叉的 2,500 万个交换计数。

### 用原始 VCF 复算无约束结果

`audit_vcf` 是独立的开发验收器，链接 zlib，按原始列流式计算，逐树核对分数、所有 NNI 差值和折叠划分。它只接收单一 contig、所有记录通过筛选、仅含 GT 的 SNP VCF 和未加旧树约束、主树为二叉的运行目录。固定树复核时按 run.json 记录的可降分 NNI 次数独立核对，从头建树时仍要求零次。遇到不支持的记录会明确失败。每列把不同等位编号当作不同状态，单位代价下这与按碱基名称评分等价。记录多等位、缺失、杂合及同型剂量。对多个目录的对照仅需读一次输入。

```bash
build/audit_vcf cohort.vcf.gz runs/fast runs/local
```

## 开发专用性能对照

`search_benchmark` 需单独编译，仅供测试。以下命令生成三组合成比对和一份单倍体 VCF。`quality` 生成小型含噪矩阵，从同一初始结果执行两种局部搜索，用独立 Sankoff 复核三棵树并检查最终合法 NNI。固定编译工具链以复现随机排列。

```bash
cmake --build build --target search_benchmark --parallel 4
work=$(mktemp -d)
for panel in sparse conflict hotspots; do
    build/search_benchmark "$panel" | gzip -1n > "$work/$panel.fa.gz"
    for mode in fast adaptive thorough; do
        /usr/bin/time -v stage/bin/🧬MY-Lineage -q -t 12 --seed 20261226 \
            --search "$mode" -i "$work/$panel.fa.gz" -o "$work/$panel-$mode"
    done
done
build/search_benchmark haploid | gzip -1n > "$work/haploid.vcf.gz"
build/search_benchmark read "$work/haploid.vcf.gz"
build/search_benchmark poly
build/search_benchmark stars-fa 10000 > "$work/stars.fa"
build/search_benchmark stars-nwk 10000 > "$work/stars.nwk"
/usr/bin/time -v stage/bin/🧬MY-Lineage -q -t 8 --search adaptive --backbone-mode exact \
    -i "$work/stars.fa" -g "$work/stars.nwk" -o "$work/stars"
build/search_benchmark quality 1 900 > "$work/scores.txt"
```

`sparse` 含 4,377 叶、44,554 列。`conflict` 与 `hotspots` 各有 4,608 叶、27,648 列，后者加入四个内部变化复杂的局部区域。用 `hotspots 4320 722`、`hotspots 5375 713` 改变样本数和模拟种子。`poly` 对 480 叶的混合高阶旧树进行一次完整 NNI 检查。两条 `stars` 命令按相同叶数生成含相邻多叉节点的旧树和单列比对，叶数须为 8 的倍数。理论候选数为 N²/4，严格模式下全部受阻，其中 N²/64 个能降低分数。`read` 只测试输入和稀疏编码。

历史候选队列对照固定使用 `--search fast`。只在具备相同授权输入时运行真实基准。用 `DATA` 指向含 `input.fa` 与 `raxml.raxml.bestTree` 的原 5,000 人输入目录。基准会核对两个文件的已知 SHA-256。源码包含未改的对照 ZIP，另有 `tools/reference-queue.patch` 用于在构建目录中生成仅撤回候选队列优化的同版本对照。启用此对照需要 `patch`。

```bash
mkdir -p baseline tmp
unzip -n MY-Lineage-handoff/vendor/delphy-mp-cpp.zip -d baseline
cmake -S baseline/delphy-mp -B baseline/build -DCMAKE_BUILD_TYPE=Release -DABSL_BUILD_TESTING=OFF
cmake --build baseline/build --parallel 4 --target delphy-mp
cmake -S . -B build -DMY_COMPARE_QUEUE=ON
cmake --build build --parallel 4
cmake --install build --prefix "$PWD/stage"
build/trace_before 600 tmp/before.fa > tmp/before.trace
build/trace_current 600 tmp/current.fa > tmp/current.trace
cmp tmp/before.trace tmp/current.trace
build/benchmark "$DATA/input.fa" "$DATA/raxml.raxml.bestTree" \
    baseline/build/delphy-mp stage/bin/🧬MY-Lineage bench-data/set-01 build/before_queue
```

`benchmark` 使用 fork、execv 和 wait4 串行运行，先对输入的只读描述符请求一次清洁页回收，记录驻留比例。随后轮换运行方向，测三轮已缓存输入，再做两个附加种子。不会清空系统级缓存。每次子进程单独记录时间、峰值和退出码。程序比较所有主种子运行的结果文件，并重新读原始 FASTA，独立计算代表树的总分和两列差值。以完整位集计算参考及跨种子匹配率、覆盖率、nRF。成功阶段可按相同配置续跑。更换任何可执行文件请使用新目录。

本地评估材料与真实结果单独保留。分发包仅带源码、构建支持、人工样例、许可与说明，二进制包只安装一个用户入口。

## 本地打包与解包复验

准备一个独立的 Release 构建目录和安装前缀。以下命令适用于支持 POPCNT 的 Linux x86-64，`HTS_ROOT` 指向含有静态 HTSlib 的前缀。静态库本身也应避免嵌入个人目录。打包检查器会拒绝带个人目录、缓存、意外数据或额外用户命令的安装树。输出目录 `dist` 和复验目录必须是新路径。

打包脚本在目标目录的父目录内暂存两份归档，校验成功后一起重命名到指定位置。父目录应已存在。若压缩失败或目标已被占用，原有文件保持不变。脚本退出时清理自己创建的临时目录。

```bash
mkdir -p tmp
export TMPDIR="$PWD/tmp"
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DMY_STATIC_HTS=ON -DHTS_ROOT="$HTS_ROOT" -DMY_POPCNT=ON
cmake --build build-release --parallel 4
ctest --test-dir build-release --output-on-failure
cmake --install build-release --prefix "$PWD/stage-release"
bash tools/package.sh build-release stage-release dist
(cd dist && sha256sum -c SHA256SUMS)
check=$(mktemp -d "$TMPDIR/unpack-XXXXXXXX")
for archive in dist/*.tar.gz; do tar -xzf "$archive" -C "$check"; done
src="$check/MY-Lineage-0.2.4-source"
bin="$check/MY-Lineage-0.2.4-linux-x86_64"
build-release/package_check "$src" "$bin"
"$bin/bin/🧬MY-Lineage" --version
bash "$src/MY-Lineage-handoff/tests/check.sh" "$bin/bin/🧬MY-Lineage" "$check/runs"
build-release/contract "$src/MY-Lineage-handoff/tests" "$check/runs"
cmake -S "$src" -B "$check/build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$check/build" --parallel 4
ctest --test-dir "$check/build" --output-on-failure
cmake --install "$check/build" --prefix "$check/stage"
bash "$src/MY-Lineage-handoff/tests/check.sh" "$check/stage/bin/🧬MY-Lineage" "$check/rebuilt"
"$check/build/contract" "$src/MY-Lineage-handoff/tests" "$check/rebuilt"
```

源码包的 `MY-Lineage-handoff/tests` 只含人工数据和原有独立验收器。样例自带的人工 ID、树及分数用来校验新增放置和旧投影。二进制包仅附两个小型输入和一棵旧树。项目本机的性能表与实际用户输入不参与打包。

`tools/release-files.txt` 逐项列出本项目发布的源码、测试、工具、说明与许可。CMake 只安装清单内的文档和许可。检查器要求两个包的说明和许可逐字节一致，并核对源码版本、唯一用户命令的 ELF 标识、执行权限和内嵌版本。离线检查器不会运行解包后的程序。本地打包脚本还会执行待发布程序的 `--version`，核对退出状态、程序名、版本号和核心修订号格式。新增或删除发布文件时，请人工核对清单变更并在 `tools/package_check.cpp` 更新对应摘要。修改既有源码的内容不需要改清单。

检查器还固定了 `third_party/` 下 1,610 份依赖文件的路径和内容。对照值为相对路径按字节排序后，每行按 `sha256sum` 格式记录摘要与路径，再对整个列表计算的 SHA-256。任一额外文件、空目录或缺失项都会导致打包失败。构建产物和本地数据请放在独立目录。

`tools/release-fixtures.sha256` 固定了原始交接清单中 49 个测试文件和 Delphy 归档的路径与摘要。独立检查器内置清单本身的 SHA-256。打包前和解包复验时，额外文件、缺失文件、字节变化和符号链接都会使校验失败。二进制包的三个示例复用同一清单中的摘要。请勿按工作目录现状自动刷新清单。

CTest 的 `package_test` 对私有副本做增删改和符号链接反例测试。`ui_test` 通过 Linux 伪终端测试真彩、无色、ASCII、错误、中断、调整窗口大小和输出提交失败，并核对进度开关不影响双树与三张表。两者不改写交接材料。


## 0.2.2 证据复核

参见 [诊断表与判据](evidence.md)。`src/score.cpp` 的 `trace_columns` 复用分块树消息，按需枚举改变 NNI 分差的位。稀疏输出直接写临时目录，不分配边数乘位点数的矩阵。该额外扫描串行进行。每条二叉内边的两组投票净值与正式 NNI 分差交叉检查，逐列步数之和须与全树 MP 相同。`src/evidence.cpp` 按组扫描边区间，冲突组单独汇总稀疏变异和缺失区间。复杂度随分组数和冲突组数增加。发布前回读证据文件校验 SHA-256。

`tests/evidence_test.cpp` 对四叶的全部 625 个模式及随机树用独立 Sankoff 计算逐列步数、交换分差和屏蔽单个观测后的步数。固定树模式允许保留仍可改善的主树，折叠沿用诊断树规则。普通建树模式仍要求合法负差交换为零。
