# 如何追踪分支冲突

每次输入一份对齐核酸序列或单一 contig 的 VCF。无需指定物种、染色体、遗传标记或命名体系。沿用原有[输入和缺失处理规则](input.md)。下列诊断使用等代价最大简约法，不会根据参考分组修树、删位点或删样本。

## 选择入口

| 已有资料 | 命令 |
|---|---|
| 只有比对 | `🧬MY-Lineage -i alignment.fa -o runs/new --search adaptive --evidence` |
| 还有参考分组 | `🧬MY-Lineage -i cohort.vcf.gz -o runs/check --groups groups.tsv -t 4` |
| 复核已生成的树 | `🧬MY-Lineage -i alignment.fa --audit-tree runs/new/primary.nwk --groups groups.tsv -o runs/audit` |

`--groups` 和 `--audit-tree` 各自自动开启 `--evidence`。建树时可同时指定 `--diagnostics` 保存搜索过程和备选树。复核时提供包含全部输入叶的 Newick，程序只重算主树分数、局部交换、折叠树和证据。可使用 `--outgroup` 改变显示根。复核时根目录 samples.tsv 的 role 为 `audit`。复核不能与 `-g`、`--search`、`--seed` 或 `--diagnostics` 合用。复核不继承旧树保护约束，主树上可能仍有可降分交换。分析带保护约束的增样结果时，请直接在增样命令加 `--evidence`。

## 可复现实例

在安装目录下运行以下命令。这里用一个人工分组故意与序列的主要信号交叉。

```bash
printf '>A\nAAAAN\n>B\nAAACN\n>C\nCCCAN\n>D\nCCCCN\n' > trial.fa
printf 'group\tsample\trole\ntrial\tA\tmember\ntrial\tC\tmember\n' > trial.tsv
bin/🧬MY-Lineage -i trial.fa --groups trial.tsv -o runs/trial
```

主树分开 AB 和 CD。前 3 列支持这个划分，第 4 列支持 AC 和 BD，第 5 列全部未知。主树 MP 为 5。最接近的交换多 2 步，去掉任一列后仍有优势。分组 trial 的两种最近方向并列，因此样本表不会仅凭这个例子标记个体归属异常。

## 从参考分组追到原始位点

分组文件为制表符分隔的三列，表头严格为 `group`、`sample`、`role`。每组分别列出 `member` 成员和可选的 `ignore` 排除对象。该组未列出的样本均属于对照。没有标签的样本若不宜作对照，应逐组列为 `ignore`。成员与对照各至少 2 人或样本。同一样本可以出现在不同组，不允许在一个组重复出现。组名必须为有效 UTF-8，不能含控制字符或仅由空格组成。组名不推断层级，需要检查父组时显式列出其全部成员。

用 `--groups` 时先看输出目录的 `evidence/` 下四张表。

1. **groups.tsv** 的 `primary_state` 对应主树，`state` 对应折叠树。有一条边可分开成员和对照时为 `match`。某条边两侧都同时出现成员和对照时为 `conflict`。其余为 `unresolved`。未解析与冲突分开报告。忽略指定样本后，仅考虑两侧各有至少两个有效样本的折叠树内边。最近分支取这些边两个方向中 Jaccard 最大的一侧，分母为成员数加混入数。并列数见 `ties`，先选原始分差大者，再按边号及方向顺序取首个。无合格内边时报告 NA。`distinct_sides` 统计这些并列方向实际包含多少种有效样本集合。忽略叶子可让不同边对应同一集合。
2. **group_edges.tsv** 给出主树上所有交叉内边，`retained=1` 表示折叠后仍存在。用 `edge_id` 连接根目录的 `edges.tsv` 和下述分支表。`interval` 指主树 DFS 序号在 lo 到 hi 闭区间内的一侧，`complement` 指另一侧。
3. **group_samples.tsv** 给出折叠树冲突组相对最近分支的缺失成员和混入样本。当 `distinct_sides` 大于 1 时仍展示所选方向的差异，此时无法唯一定位涉及的样本。多个嵌套分组可能涉及同一个样本。
4. **group_sites.tsv** 对主树冲突组列出两类观测。两侧各至少有 2 个已知值、各自内部一致且碱基不同为 `match`。两侧共有至少两种相同碱基为 `crossing`。列出两侧 A,C,G,T 计数和未知数。未列出的位点对这两个判据均无命中。此表描述分组观测，交换分差另见分支表。

## 无需参考分组的五张表

所有编号从 1 开始。`column` 指输入过滤后保留的列序号，`position` 是 FASTA 比对列或 VCF 原始 POS。样本用 `input_rank` 连接根目录的 samples.tsv。各证据表的 SHA-256 见 run.json 的 evidence 对象。

| 表 | 判读 |
|---|---|
| branches.tsv | 每条主树内边列出原始最小 NNI 分差、是否保留和是否受保护。支持及反对计数对应根目录 edges.tsv 中的两个交换，support_both 和 oppose_any 按列去重。 |
| branch_sites.tsv | 每条二叉内边只写出至少一个交换会改变步数的列。delta 为交换后减当前步数，正值支持当前边，负值支持交换，零为平分。两个分差各自逐列求和等于 edges.tsv 中对应值。 |
| sites.tsv | 列出全部保留列。已观察到 k 种碱基时下界为 max(0,k−1)，excess 为实际步数减下界。consistency_index 为下界除以步数，零步记 NA。excess_steps 提示额外变化，multiallelic 表示观测到三种或更多碱基。 |
| samples.tsv | private_calls 统计至少有两个已知观测且该样本的碱基只出现一次的列。recurrent_terminal 是下表的行数。excess_drop 为其中屏蔽该样本会减少额外步数的列数。unique_group_mismatches 只统计折叠树冲突且最近有效样本集合唯一的分组。 |
| sample_sites.tsv | 在 excess 大于零的列，若将单个观测改为未知能让固定拓扑少一步，就记录样本、列、坐标和碱基。若该碱基只出现一次，屏蔽它也会让下界少一步，故 excess_drop 为 0。其他记录为 1。不同观测的效果可能重叠，不能直接相加推算同时移除的效果。 |

### 分支稳定性

二叉内边两端各有三个邻居。单列对每个 NNI 分差的贡献为 −1、0 或 +1。按所有候选中的最小分差（含约束禁止的交换）分类。

| stability | 含义 |
|---|---|
| conflict | 有交换能降低 MP，需核对约束或输入树 |
| tie | 存在同分交换 |
| one_site_sensitive | 最小优势 1 步，去掉某一支持列即可出现平分 |
| stable_single_deletion | 最小优势至少 2 步，删除任意单列仍优于这两个固定交换 |
| polytomy | 端点含多叉，保留原始分差，双交换明细记 NA |

稳定性只比较当前边的相邻交换，不代表 bootstrap 支持概率或全局正确性。短片段内相关位点可能共享同一个信号。

### 筛查阈值

样本或位点缺失率达到 10% 标为 high_missing，完全未知另记 no_calls。缺失数、私有观测数和屏蔽后可减少额外步数的列数（excess_drop）分别按全队列计算中位数及中位绝对偏差 MAD。计数至少 3 且严格超过中位数加 3.5 × 1.4826 × MAD 时标记相应 outlier。MAD 为零时仍须满足计数下限。最近有效样本集合唯一且出现成员差异时标记 group_mismatch。阈值为筛查默认值。采样不均、真实长枝、缺失模式、趋同或参考分组差异均能产生信号，请结合原始观测复查。
