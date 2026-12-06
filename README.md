# UPLC-MS 谱图解析 · Agent Skill

`uplc-ms-interpretation` 用于合成反应筛选中的 UPLC-MS 数据解析。研究者提供进样、条件表和分析问题，Agent 整理任务单并调用随包的 Python 程序。每批输出结果 Excel、逐针证据 PDF、Markdown 总结及复算资料。

| 你想知道什么 | 可得到的结果 |
| --- | --- |
| 已知产物在哪些条件下检出，响应有多大？ | 目标与主内标的响应比。满足同板可比条件时计算相对产率，有适用的独立 NMR 校准时计算绝对收率。 |
| 哪些底物支持一组理论产物？ | 用两种找峰方法复核候选，按实际采集极性汇总达标底物、质量组和通过空白筛查的子集。 |
| 哪些未知峰随条件变化？ | 逐针峰记录、检出矩阵和条件间响应倍数，保留缺测及归组歧义。 |
| 应优先分离哪一针、哪个峰？ | 结合实测谱图、获准评估的候选结构和文献证据，分别评价预期新颖性与可分离性。 |

## 一键安装与更新

准备好 Git 和 Node.js 22.20 或更高版本后，在要使用技能的项目目录运行。以下命令为当前项目的 Codex 安装完整技能：

```powershell
npx skills add Skurau/uplc-ms-interpretation --skill uplc-ms-interpretation --agent codex --copy --yes
```

希望在当前用户的所有项目中使用时，在命令末尾加 `-g`。使用其他 Agent 时只需更换 `--agent` 后的标识，见下表。安装完成后新开 Agent 会话。[Skills CLI 命令](https://github.com/vercel-labs/skills/blob/main/docs/commands.md) · [支持的 Agent](https://github.com/vercel-labs/skills/blob/main/docs/agents.md)

| 安装范围 | 查看已安装技能 | 只更新本技能 |
| --- | --- | --- |
| 当前项目，在原项目目录运行 | `npx skills list` | `npx skills update uplc-ms-interpretation -p` |
| 当前用户，安装时加 `-g` | `npx skills list -g` | `npx skills update uplc-ms-interpretation -g` |

## 选择 Agent 与调用

| Agent | 安装参数 `--agent` | 安装后如何调用 |
| --- | --- | --- |
| Codex | `codex` | 输入 `$uplc-ms-interpretation`，后接任务要求。[文档](https://developers.openai.com/codex/skills/) |
| Claude Code | `claude-code` | 输入 `/uplc-ms-interpretation`，后接任务要求。[文档](https://code.claude.com/docs/en/skills) |
| Qwen Code（通义千问） | `qwen-code` | 用 `/skills` 查看，再点名技能。[文档](https://qwenlm.github.io/qwen-code-docs/en/users/features/skills/) |
| Kimi Code CLI | `kimi-code-cli` | 输入 `/skill:uplc-ms-interpretation`。[文档](https://moonshotai.github.io/kimi-cli/en/customization/skills.html) |

## 首次调用

安装后打开新的 Agent 会话，按上表选择技能。下面这段话可以直接使用，替换数据路径、研究问题和输出目录即可。

> 请使用 uplc-ms-interpretation 技能，分析 D:\LCMS\batch-01\data 下的色谱。条件表、目标产物和内标资料在 D:\LCMS\batch-01\attachments。请比较各条件下目标与主内标的响应比。先列出逐针映射、拟用方法和待确认项，确认后把中文结果写入 D:\LCMS\batch-01\output-v1。

Agent 会将材料整理为任务单。缺少关键输入时，预检会列出需要补充的问题。首次建立方法时可先核对代表样品试算图，确认后将任务单从 `draft` 改为 `frozen`。已有冻结任务单时，直接提供任务单路径、数据根、附件根及新的输出目录即可。[任务单模板](assets/task-sheet.template.json) · [输入格式](references/input-contract.md) · [方法参数](references/analysis-methods.md)

**查看结果。** 先打开 `summary.md` 看批次结论，再从 `results.xlsx` 的页码跳到 `evidence.pdf`，核对具体进样的曲线和积分边界。`reproduce/` 保存任务单、完整精度记录、校验回执和复算步骤。报告默认中文，在任务单中设置 `"report_language": "en"` 可输出英文。

<details>
<summary>首次在新机器上运行分析：准备 Python 环境</summary>

实际分析会核对 Windows x64 上的 Python、计算库和二进制文件。已有与[发布清单](release.json)匹配的环境可直接使用；新机器可在技能目录用随包的 Conda 锁文件创建环境。

```powershell
conda create -n uplc-ms-2 --file .\assets\windows-conda-explicit.txt
conda activate uplc-ms-2
```

报告使用楷体（KaiTi）和 Times New Roman。读取 Waters `.raw` 目录还需要匹配的 32 位 Waters DAC COM 组件；使用数值色谱 CSV 时无需 DAC。[完整环境说明与验证步骤](references/runtime.md)

</details>

<details>
<summary>已准备好任务单，直接在命令行运行</summary>

在已配置好分析环境的 Windows x64 机器上，进入技能目录后执行。`--root` 左侧名称须与任务单的 `root_id` 对应，右侧填写本机实际目录。将 `release` 输出的版本和摘要分别填入任务单的 `skill_release.release_id` 和 `skill_release.sha256`。

```powershell
python .\scripts\run.py run `
  --sheet 'D:\LCMS\batch-01\task-sheet.json' `
  --root 'raw_data=D:\LCMS\batch-01\data' `
  --root 'attachments=D:\LCMS\batch-01\attachments' `
  --out 'D:\LCMS\batch-01\output-v1'

python .\scripts\run.py verify 'D:\LCMS\batch-01\output-v1'
```

若返回 `preflight_blocked`，查看输出目录旁的 `output-v1.preflight.json`，补齐对应项目后重新运行。`verify` 核对已封存的文件和摘要。

</details>

**验证范围。** 客户端目录与调用方式依据各产品文档整理。2.0.0 的分析和报告流程已在单台 Windows 上用合成数值谱验证。真实 Waters RAW 端到端验证、各客户端逐一实跑，以及不同 CPU 的双机独立验收仍待完成。[发布清单](release.json) · [运行环境与资格](references/runtime.md)
