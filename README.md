# UPLC-MS 谱图解析技能

`uplc-ms-interpretation` 是面向合成化学与反应条件筛选的 Codex 技能。它将进样、反应条件、实测谱图和分析方法关联起来，一批样品可组合执行以下任务。

| 研究问题 | 任务 ID | 主要结果 |
| --- | --- | --- |
| 哪些条件下检出目标产物，响应有多大？ | `known_target` | 目标与主内标的响应比。满足同板可比条件时给出相对产率，有适用的独立 NMR 校准时给出绝对收率。 |
| 哪些底物和条件支持理论候选？ | `candidate_comparison` | 用两种找峰方法复核候选，按实际采集极性核对离子，分别汇总底物、质量组和通过背景筛查的子集。 |
| 哪些未知峰随条件变化？ | `feature_tracking` | 逐针峰记录、检出矩阵和条件间响应倍数，区分缺测、未检出及归组歧义。 |
| 哪个峰组值得优先分离鉴定？ | `structure_hypothesis` | 结合实测峰、获准使用的结构候选和文献证据，分别评估预期新颖性与可分离性，列出优先级和待验证项。 |

## 安装

当前发布面向 **Windows x64**。准备可用的 Conda、楷体（KaiTi）及 Times New Roman。处理 Waters `.raw` 目录还需要与发布清单匹配的 32 位 Waters DAC COM 组件。使用数值色谱 CSV 时无需 DAC；CSV 至少包含以分钟为单位的 `rt_min` 和 `intensity`，定量及条件比较还需相应的通道、单位和方法信息。[输入格式](references/input-contract.md)

下载并解压完整发布包，或检出包含完整技能的仓库版本。在 **`SKILL.md` 所在目录**打开 PowerShell，首次安装运行以下命令。

```powershell
$skillDir = Join-Path $env:USERPROFILE '.agents\skills\uplc-ms-interpretation'
if (Test-Path -LiteralPath $skillDir) { throw '安装目录已存在，请参照下文的更新步骤。' }
New-Item -ItemType Directory -Path $skillDir -Force | Out-Null
$items = 'SKILL.md', 'README.md', 'release.json', 'assets', 'references', 'scripts', 'tests', 'wheelhouse'
Copy-Item -LiteralPath $items -Destination $skillDir -Recurse -ErrorAction Stop
Set-Location -LiteralPath $skillDir

conda create -n uplc-ms-2 --file .\assets\windows-conda-explicit.txt
conda activate uplc-ms-2
python .\scripts\run.py release
```

最后一条命令会校验包内文件，输出 `release_id` 和完整的 `release_sha256`。要检查当前环境能否从合成色谱生成并回读报告，可在同一窗口运行端到端测试，成功时末行显示 `OK`。

```powershell
python -B -m unittest discover -s tests -p test_workflow.py -v
```

## 在 Codex 中调用

安装后打开一个新对话，输入 `$uplc-ms-interpretation`，说明研究问题、允许使用的数据位置和输出目录。例如：

> $uplc-ms-interpretation 请使用 Conda 环境 uplc-ms-2，分析 D:\LCMS\batch-01\data 下的色谱。样品与条件对照表、目标和内标资料在 D:\LCMS\batch-01\attachments。请比较各条件下目标产物与主内标的响应比，先列出进样映射、方法和待确认项；确认后将中文结果写入 D:\LCMS\batch-01\output-v1。

技能可以从材料起草任务单。输入缺项时，预检会列出问题；建立新方法时，可先查看代表进样的试算谱图。确认后将任务单从 `draft` 改为 `frozen`，再生成正式交付。已有冻结任务单时，直接提供任务单路径、数据根和输出目录即可。

## 在命令行运行

在已激活的环境和技能目录中运行。先将[任务单模板](assets/task-sheet.template.json)另存到批次目录，填写批次、任务、来源、逐针映射和方法。将 `release` 命令输出的版本号和**完整摘要**分别填入 `skill_release.release_id` 和 `skill_release.sha256`。各任务有[方法参数示例](references/analysis-methods.md)。

```powershell
python .\scripts\run.py run `
  --sheet 'D:\LCMS\batch-01\task-sheet.json' `
  --root 'raw_data=D:\LCMS\batch-01\data' `
  --root 'attachments=D:\LCMS\batch-01\attachments' `
  --out 'D:\LCMS\batch-01\output-v1'

python .\scripts\run.py verify 'D:\LCMS\batch-01\output-v1'
```

`--root` 左侧名称对应任务单的 `root_id`，右侧是本机路径。若返回 `preflight_blocked`，查看输出目录旁的 `output-v1.preflight.json`，补齐所列项目后重跑同一条 `run` 命令。`verify` 用于核对已封存的文件和摘要。对比两份独立运行的结果，可使用 `python .\scripts\run.py compare <结果目录A> <结果目录B>`。

| 交付物 | 用法 |
| --- | --- |
| `results.xlsx` | 查看逐针结果、统计分母、状态及对应的证据页码。 |
| `evidence.pdf` | 按 Excel 页码核对实测曲线、候选峰和积分边界。 |
| `summary.md` | 阅读批次结论、分析范围、关键证据与待定事项。 |
| `reproduce/` | 查看任务单、方法、完整精度记录和校验回执；其中的 `reproduce.md` 给出从原始材料复算的步骤。 |

报告默认中文，在任务单中设置 `"report_language": "en"` 可生成英文报告。2.0.0 已在单台 Windows 上完成合成数值谱端到端验证。`qualification_pending` 表示本机结果已封存，双机资格待验。当前发布的真实 Waters RAW 端到端验证及不同 CPU 的双机独立验收仍待完成。[运行环境与验收范围](references/runtime.md)

## 更新与复算

1. **更新技能。** 获取新版本的完整发布包，在新包目录运行 `python .\scripts\run.py release` 核对版本和摘要。把旧技能目录备份到 `.agents\skills` 之外，使原安装位置空出，再按安装步骤复制整套新包。
2. **选择运行环境。** 新旧 `assets/windows-conda-explicit.txt` 一致时可复用原环境。锁文件变化时，按新包清单创建不同名称的环境，保留旧环境供历史批次复算。用选定的环境运行上面的端到端测试，再打开新的 Codex 对话。
3. **处理批次。** 新批次使用新包摘要。复现已有结果时，沿用原任务单、原发布包和兼容环境。更正峰归属或报告时，更新对应修订号并使用新的输出目录；同一发布版本可通过 `--previous` 引用前一次封存的结果。[批次更正规则](references/runtime.md#修订)

**提交仓库时保留发布文件的原始字节。** Git 自动转换换行会导致校验失败。首次暂存前，可在技能目录的 `.gitattributes` 中设置 `* -text`；提交后在干净检出的副本中运行 `python .\scripts\run.py release` 核验。根目录的 `README.md` 不参与发布摘要。维护者修改程序、方法、模板或依赖后，应登记新版本、重建清单并重新测试。[发布清单生成脚本](scripts/build_release.py)
