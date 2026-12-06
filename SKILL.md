---
name: uplc-ms-interpretation
description: 按已确认任务单解析 UPLC-MS 数值色谱或 Waters RAW，完成已知目标检出与定量、理论候选筛查、未知峰条件比较和结构假说排序，生成可复核的逐针报告。适用于新批次、复算及有来源的更正。
metadata:
  version: "2.0.1"
---

# UPLC-MS Interpretation

以本次请求、授权附件和实际采集数据为依据。区分实测信号、候选归属、定量和结构确认。进入技能目录后运行唯一业务入口 `scripts/run.py`。程序以 `release.json` 核对所用版本、数值环境、读取器和排版资源。

## 接收任务

1. 自由文字请求先整理为[任务单](assets/task-sheet.template.json)。向用户展示实际任务、样品范围、损失的覆盖、所用默认值或方法及来源。有现成确认的任务单和答案时直接使用。仅使用用户提供或授权的来源；历史报告、推导结果和机器缓存不充当新输入。
2. 按[输入约定](references/input-contract.md)登记来源、逐针映射、方法和物理通道。由程序生成待答问题及选项，转述问题并记录用户选择的具体值。重测、分母、不同目标的主内标和积分边界均保留对象和来源。预检缺必需项时暂停整批。查看输出目录旁的 `.preflight.json`。
3. 新方法先用已登记的代表进样试读、试算并展示代表谱图、替代选择及其影响。确认后将同一任务单改为 `frozen`，再次调用同一入口。完整有效的已批准方法可以直接进入正式计算。遇到读谱后的单针故障，保留该针及具体原因。

## 选择科学任务

| 用户要判断的问题 | 任务 ID | 处理依据 |
| --- | --- | --- |
| 目标是否检出、条件间响应或收率如何 | `known_target` | 核对目标和主内标的实际检测器、参照、峰与可比方法。全板相对值与独立 NMR 校准收率分别给出。[定量标准摘录](references/known-target-standard.md) |
| 理论质量组在哪些底物和条件中获得支持 | `candidate_comparison` | 同一份曲线用固定双方法核对，实际采集决定极性。分别统计底物、质量组及背景核查子集。 |
| 未知峰组随条件如何变化 | `feature_tracking` | 核实覆盖、校正 RT、归组歧义和量值口径。比较方向固定 B/A，缺覆盖和可靠未检出分别保留。 |
| 哪些候选值得分离鉴定 | `structure_hypothesis` | 同时交付未知峰追踪。按获准候选与文献快照评价预期新颖性、可分离性及综合优先级；鉴定反馈产生新版本。 |

四类方法的可执行参数、附件格式及限制见[科学方法](references/analysis-methods.md)。依据不足的输入保留待评；需要补充通道或结构证据时指出具体缺口。仅使用数值导出时明确覆盖起点。AI 新提出的假说或实时检索线索只能作为另行标识的探索性解读，需用户授权后才能成为新版正式输入。

## 运行和交付

结果 Excel 的所有表头、数据格和字段字典均须水平居中、垂直居中，保留自动换行。交付前回读工作簿核对该格式。

```powershell
python scripts/run.py release
python scripts/run.py run --sheet <任务单.json> --root raw_data=<数据目录> --root attachments=<附件目录> --out <本版输出目录>
python scripts/run.py verify <已封存输出目录>
python scripts/run.py compare <独立结果A> <独立结果B>
```

使用相符的 Python 环境；路径含空格时给整个参数加引号。按任务单实际用到的逻辑根传参。首次配置、RAW 通道规范和资格核对见[运行与资格](references/runtime.md)。正式交付为 `results.xlsx`、`evidence.pdf`、`summary.md` 和 `reproduce/`。默认中文，可在任务单选英文。[报告约定](references/reporting.md)与[字段字典](assets/field-dictionary.json)规定表、单位、空值、正式章节与证据页码。

更正后保留旧目录，更新任务单及对应修订，指向新输出位置。相同输入和发布的同版结果直接复核既有封存。报告中保持同一针、同一证据对象的引用。一台机器的合成回归和本机回读用于核对实现；真实双机资格由独立评价端在发布包之外登记。

