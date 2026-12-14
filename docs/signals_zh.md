# 系统发育信号

[文档目录](README_zh.md) · [首页](../README_zh.md) · [English](signals.md)

本页：[Lambda](#pagels-lambda) · [K 与 PIC](#系统发育-kphylok) · [二元性状 D](#系统发育-d)

Pagel's lambda、K、独立对比及二元性状 D。物种组合的 [NRI/NTI 和群落 SES](null_models_zh.md)另列说明。

本页示例共用以下四物种树。

```julia
using EvoKits

tree = mktempdir() do dir
    path = joinpath(dir, "example.nwk")
    write_tree(path, "((A:1,B:1):1,(C:1,D:1):1);")
    read_tree(path)
end
```

## 连续性状

### Pagel's lambda

`pagel_lambda` 在系统发育 GLS 模型下估计连续单变量性状的 Pagel's lambda。使用有根、严格二叉的超度量树，枝长须有限且非负，根到各 tip 的高度须为正。按树 tip 顺序提供有限性状值。

```julia
trait = [1.2, 2.1, 1.8, 2.4]
lambda_result = pagel_lambda(tree, trait)
lambda_result.lambda
lambda_result.ci_lower, lambda_result.ci_upper
lambda_result.p_value
summary_pagel_lambda(lambda_result)
```

Lambda 为零时只有对角方差，为一时恢复布朗运动协方差。搜索从零开始，上界为变换后所有枝长仍非负的最大 Lambda。对超度量树，上界等于叶节点高度除以最深内部节点高度，可以超过 1。似然只在协方差正定时计算。若树上没有共享枝长，似然与 Lambda 无关，此时返回 `lambda=0`，区间为 `[0, Inf]`。

`PagelLambdaResult` 包含拟合值、收敛信息、似然、残差方差和 `fit` 元组。似然区间 `ci_lower`、`ci_upper` 取相对最优值下降 1.92 的交点。一侧未达到该阈值时，区间延伸到该侧搜索端点。似然比检验 `lr_stat`、`p_value` 以 lambda 为零作为零模型。AIC 计入截距、残差方差和 lambda。性状为常数时返回 `success=false`。`summary_pagel_lambda` 使用 `logLik` 与 `AIC` 字段名。

表格数据可指定性状列，以及可选的分类单元列；分类单元列会在拟合前按 `tree.tip_labels` 对齐：

```julia
using DataFrames

data = DataFrame(species = tree.tip_labels, body_size = trait)
lambda_result = pagel_lambda(
    tree,
    data,
    :body_size;
    taxon_col = :species,
    profile_points = 101,
)
```

`root_model` 的 `:random` 和 `:fixed` 都使用同一个 GLS 截距拟合。`max_iterations` 与 `rel_tol` 控制优化，`profile_points` 设置定位似然区间交点的网格。

`align_traits_to_tree(tree, table; taxon_col=:species, trait_cols=:body_size)` 按 tip 标签对齐表格。每个树 tip 必须有对应行，表中多余物种会被忽略，重复标签会报错。选择单个性状返回向量，选择多个性状返回 tip × 性状矩阵。多性状允许以 `NaN` 表示缺失，每行每列至少有一个观测值。直接传入向量或矩阵时，输入须已按 `tree.tip_labels` 排列。

### 系统发育 K（PhyloK）

`phylogenetic_signal_k` 使用 GLS 均值计算连续性状的 Blomberg's K。置换检验沿用 picante，以观测 PIC 方差在 tip 置换结果中的秩计算 p 值。phytools 置换检验使用 K 的秩。

```julia
using Random

k_result = phylogenetic_signal_k(
    tree,
    trait;
    permutations = 999,
    rng = MersenneTwister(20260717),
)

k_result.k
k_result.p_value
k_result.z_score
k_result.pic_variance_observed
```

返回的 `PhyloSignalResult` 包含 `k`、观测及零模型 PIC 方差汇总、`p_value`、`z_score`、重排后的 `trait`、`tip_labels`、`valid_replicates`、`permutations` 和 `status`。如果性状向量尚未按树排序，可以提供 `tip_labels`：

```julia
k_result = phylogenetic_signal_k(
    tree,
    [1.8, 1.2, 2.1, 2.4];
    tip_labels = ["C", "A", "B", "D"],
    permutations = 999,
)
```

通常，`K` 约为 1 表示接近布朗运动参考模型，`K > 1` 表示更强的系统发育保守性，`K < 1` 表示信号弱于布朗运动预期。p 值根据有效 tip 置换结果的秩计算；显式传入 `AbstractRNG` 可复现置换结果。默认 RNG 为 `StableRNG(20260713)`。

PhyloK 要求有限性状值，以及与 PIC 方差计算相同的严格二叉、正枝长树条件，不接受缺失值。设置 `permutations = 0` 可只计算观测统计量。

同一个性状可用于独立对比和 K 检验。

```julia
pic = phylogenetic_contrasts(tree, trait)
signal = phylogenetic_signal_k(tree, trait; permutations = 999)
signal.k
signal.p_value
```

PIC 目前要求严格二叉树和正枝长。如需处理多分叉树，请显式使用 `multi2di`；性状缺失值会被拒绝。

## 系统发育 D

`phylo_d` 使用 Fritz-Purvis D 统计量衡量二元性状的系统发育信号，将观测节点变化总和与 tip 状态随机置换、布朗阈值模拟进行比较。

```julia
using Random

trait = [1, 1, 0, 0]  # 按 tree.tip_labels 排序
d = phylo_d(tree, trait; permutations = 999, rng = MersenneTwister(42))

d.d             # D 估计值；0 接近布朗运动，1 接近随机分布
d.p_random      # 随机零模型概率
d.p_brownian    # 布朗运动零模型概率
d.observed
d.mean_random
d.mean_brownian
```

树枝长须有限且为正，内部节点至少有两个子节点。性状须恰有两个状态且无缺失值。向量支持有限数值、`Bool` 和字符串，表格列须能转换为数值。使用 `phylo_d(tree, data, :trait; taxon_col=:species)` 按 tip 标签对齐表格。`random_weights` 按树 tip 顺序指定随机零模型的抽样权重。

`PhyloDResult` 的 `p_random` 是随机模拟变化量严格小于观测值的比例，`p_brownian` 是布朗运动模拟变化量严格大于观测值的比例。设置 `store_nodal_values=true` 可保留每次模拟的节点值矩阵。兼容属性 `D`、`DEstimate`、`Pval1`、`Pval0`、`Parameters`、`Permutations` 和 `NodalVals` 对应 caper 的字段名。

`phylo_d_subset` 通过 `min_tips`、`max_tips`、`min_nodes` 和 `max_nodes` 筛选内部支系。`PhyloDSubsetResult` 用 `tip_sets`、`d`、`raw` 等并列数组返回结果。只有一个状态的支系仍会保留，统计量为 `NaN`，对应的 `raw` 为 `nothing`。
