# RxnPathGen

[English](README.md) | 简体中文

RxnPathGen 是一个用于反应路径生成、反应网络构建和瓶颈路径分析的轻量级 Python 程序包。它从组分候选池中识别规则支持的反应，并接受状态自由能、反应自由能变化和／或活化能垒字典。

网络核心仅使用 Python 标准库。当前 Python 导入名为 `co2rr_network`，命令行入口为 `co2rr`。

## 主要功能

- 根据源端和目标端的组分候选池识别反应对。
- 构建节点及边顺序确定的有向 COO 拓扑。
- 由一个能量字典构建带属性的反应网络。
- 搜索 minimax 和 maximin 路径，重建路径并定位瓶颈边。
- 分析可达性、剪枝有效子网络、统计路径总数和节点出现频次。
- 导出 JSON、CSV 和 Graphviz DOT 文件。
- 在相应依赖可用时，按需调用 Markov、稳态分析和绘图模块。

程序包内置有限的 CO₂RR→C₂ 反应规则库，并支持自定义规则。不提供模型训练、结构优化、过渡态搜索或外部计算作业调度。

## 安装与快速开始

在仓库根目录执行：

```bash
python -m pip install . --no-deps
co2rr network examples/minimal/network.json
```

也可以直接从源码运行。PowerShell 示例：

```powershell
$env:PYTHONPATH = "src"
python -B -m co2rr_network network examples/minimal/network.json
```

核心功能不需要图框架。Markov 和稳态分析使用 NumPy，时间传播另外使用 SciPy，绘图使用 Matplotlib。这些依赖均为可选项，核心网络构建和路径搜索接口不会导入它们。

## 反应识别与 COO 拓扑

```python
from co2rr_network import recognize_reaction_pairs, make_reaction_graph

pairs = recognize_reaction_pairs(
    comp_src={"CO", "COCO"},
    comp_dst={"COCO", "COCHO"},
)
# {"CO+CO -> COCO", "COCO -> COCHO"}

(indices,) = make_reaction_graph(pairs)
# [[0, 2], [2, 1]]，逻辑形状为 (2, E)

indices, node_labels = make_reaction_graph(pairs, return_labels=True)
# node_labels == ("CO+CO", "COCHO", "COCO")
```

`comp_src` 和 `comp_dst` 是可用单组分名称的候选池，接受 list 或 set，不表示某一次反应的化学计量表。因此，偶联规则允许时，`{"CO"}` 可以提供 `CO+CO`。输出反应字符串保留重复组分和有序位点。

识别过程匹配所选规则库。未知组分不会仅因分子式能配平就被判定为反应；可以通过 `rules=` 扩展支持的机理。

COO 第一行是源节点索引，第二行是目标节点索引，两行均为普通 Python 整数列表。节点代表反应式一侧的完整状态，`CO+CO` 是一个节点。标签和边按字典序排列，集合迭代顺序不影响编号。空输入返回 `([[], []],)`，不会自动添加逆边或能量属性。

## 统一能量字典

```python
from co2rr_network import build_network, minimax_path

energies = {
    "CO+CO -> COCO": {"delta_g": 0.4, "barrier": 0.6},
    "COCO -> COCHO": {"delta_g": -0.3, "barrier": 0.2},
}

network = build_network(energies)
path = minimax_path(network, "CO+CO", "COCHO", weights="barrier")
# path["cost"] == 0.6
```

| 键和值 | 含义 |
|---|---|
| `"COCO": 0.2` | 物种或状态的形成自由能 |
| `"CO+CO -> COCO": 0.4` | 反应自由能变化 ΔG |
| `"CO+CO -> COCO": {"barrier": 0.6}` | 只提供活化能垒 |
| `"CO+CO -> COCO": {"delta_g": 0.4, "barrier": 0.6}` | 同时提供 ΔG 和活化能垒 |

可以用 `energy_type="barrier"` 或 `energy_type="delta_g"` 指定纯标量值的含义。目标物种在规则中只有唯一前驱时，可以用物种名携带逐反应能量；存在多个前驱时，应使用完整的 `"source -> target"` 键。

只提供反应式键时，拓扑直接从键构建。提供物种／状态能量时，则使用给定规则或内置 CO₂RR 规则。缺失的绝对状态能量和 ΔG 保留为 `None`，不填为零；状态能量和 ΔG 同时提供时必须一致。

能量单位为 eV。形成自由能和 ΔG 采用 U=0、pH=0 的输入参考约定；指定 CHE 条件后会一致地修正。能垒按所请求条件下的数值使用，不自动外推到其他电位。

## 路径搜索

```python
from co2rr_network import best_path, minimax_path, maximin_path

# 最小化路径中的最大原始边权，保留负值。
result = minimax_path(network, "CO+CO", "COCHO", weights="delta_g")

# 最小化路径中的最大活化能垒。
result = minimax_path(network, "CO+CO", "COCHO", weights="barrier")

# 热力学筛选采用 max(0, ΔG) 作为单步代价。
result = best_path(network, "CO+CO", "COCHO", mode="thermodynamic")
```

- `minimax_path` 最小化一条路径上的最大边权。
- `maximin_path` 最大化一条路径上的最小边权，适用于最大瓶颈容量问题。
- 两者的 `weights` 均可接受属性名、反应 ID 到权重的字典或可调用函数。
- `best_path` 提供基于 `max(0, ΔG)` 的热力学筛选，或基于输入能垒的动力学筛选，可选择 minimax 或非负代价求和目标。

minimax 和 maximin 对应不同的优化目标。高活化能垒是应降低的代价；maximin 则适用于大权重代表高容量或高可靠性的情况。原始带符号权重搜索不截断负数，也不统一平移能量。空路径的瓶颈未定义，返回 `None`。

DAG 路径计数使用 Python 任意精度整数。有环图采用有界简单路径枚举，达到限制时报告 `exact=False`。可选 Markov 分析描述一阶状态转移，其吸收概率不等于法拉第效率。

## 图的表示与数据交互

`ReactionNetwork`、`State` 和 `Reaction` 是使用标准库 `dataclass` 定义的容器。图对象保存节点列表、带属性的边列表及元数据字典。边通过字符串 ID 引用端点；路径搜索函数按需要构建邻接表。

COO 接口可以独立于这些容器使用。图核心没有使用 DGL、PyG 或 NetworkX 的图对象。

`network.save("network.json")` 将带属性网络保存为 JSON。配置驱动命令还会向指定输出目录导出 `states.csv`、`reactions.csv`、`report.json`、`network.dot` 及有效子网络，并保留已有能量表的 CSV 导入入口。

```text
co2rr network CONFIG
co2rr rules --profile direct
co2rr path NETWORK SOURCE TARGET --weight delta_g --objective minimax
co2rr paths NETWORK SOURCE TARGET
co2rr prune NETWORK SOURCE TARGET --output FILE
co2rr import-legacy INPUT OUTPUT --facet 111
co2rr plot INPUT OUTPUT
```

详细说明见 [数据接口](docs/DATA.md)、[算法说明](docs/METHODS.md) 和 [迁移说明](docs/MIGRATION.md)。

## 内置规则与示例

- `direct`：629 个状态、1102 条反应，包含脱附。
- `out`：502 个状态、957 条反应，不包含脱附。
- 自定义规则指定 `source`、`target` 和 `kind`；带位点标签的物种可另外提供分子式映射。

完整规则库示例：

```bash
python examples/full_catalog/generate_demo.py
co2rr network examples/full_catalog/network.json
```

标为 `synthetic`／`DEMO` 的能量仅用于演示软件流程，不代表研究结果。

用户提供的 Cu(100) 和 Cu(111) 能量工作簿位于 [`data/co2rr/`](data/co2rr/README.md)，附有工作表和字段说明。这些仓库数据与合成示例分别保存，不随 Python 软件包安装。

## 本地 FAIR-Chem 源码

本地提供的历史 FAIR-Chem 修改版位于 `src/co2rr_network/_vendor/fairchem/`。数值实现保留，内部模块引用和动态模块发现已适配私有命名空间。

网络核心不导入这份源码，也不自动安装它的计算依赖。原 [MIT 许可证](src/co2rr_network/_vendor/fairchem/LICENSE)、许可证原位置、子模块许可证及版权声明均予以保留。

## 开发与许可

PowerShell 示例：

```powershell
$env:PYTHONPATH = "src"
python -B -m unittest discover -s tests -v
```

仓库许可证见 [LICENSE](LICENSE)，源码归属和第三方许可说明见 [NOTICE.md](NOTICE.md)。
