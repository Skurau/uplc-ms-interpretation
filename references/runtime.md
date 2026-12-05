# 运行环境、复算与资格

技能目录可整体迁移。运行 `python scripts/run.py release` 获取当前版本号和完整发布 SHA-256，原样填写任务单的 `skill_release`。输入根目录只作定位。当前计算基线为 Windows x64、conda-forge CPython 3.12.15，完整解释器、计算库、DLL、字体文件及所用发布成员见 `release.json`。本机可从 `D:\Anaconda3\envs\chem-ai\python.exe` 启动；此路径不参与任何摘要。已附带 openpyxl、et_xmlfile 和 pypdf 的纯 Python wheel，入口在进程内加载。字体沿用 Windows 已安装的 KaiTi 和 Times New Roman。

在另一台 Windows 机器上，可用 `conda create -n uplc-ms-2 --file assets/windows-conda-explicit.txt` 建立独立环境；该文件列出已使用的公开 conda 制品及校验值。运行时仍依实际二进制、字体及 Waters 组件核验。变更制品或数值后端须重新验证。仅发布维护者运行 `scripts/build_release.py` 生成发布清单。

## Waters 与数值导出

Waters 原始目录通过 32 位 Waters DAC COM 读取。只读复制字段字典登记的采集成员到本机临时目录，再交给 DAC。读谱与采集身份使用相同文件范围。可在每针或方法中声明 `raw_functions`。下例为格式示意。函数编号、极性、名义通道、采集类型及信号单位必须相符。
```json
[
  {"function":1,"detector":"MS","polarity":"+","masses":[462],"intensity_unit":"native DAC MS intensity"},
  {"function":2,"detector":"UV","wavelengths_nm":[254],"intensity_unit":"native DAC PDA intensity"}
]
```
MS 低分辨全扫描按名义离子 ±0.5 m/z 取原生 EIC。PDA 记录距离请求整数波长最近的实际采集 bin；SIR 可用 `channel_indices` 或 `masses`，MRM 可用采集通道序号或 `transitions` 指定实际母/子离子。分段模式、极性冲突、窗口未采集或无法核实的分辨率保留诊断。CSV 保留原始字节和带类型坐标，输入格式见 input-contract.md。由原始请求直接指定的其他仪器可使用带单位、通道及覆盖说明的数值导出。仅凭单通道 EIC 无法恢复未导出的全扫描质谱或 PDA 谱。

## 修订

科学修订更新任务单中的 `revision`，重新锁定受影响的决定及依赖。版式修订保持科学输入，改变 `report_revision` 和语言等格式项。均填写 `correction` 对象，含 `kind`（science/report）、`previous_result_sha256`、`reference`、`reason`、`affected`、`old_value`、`new_value`，并使用新输出目录。当地有同一版封存时可加 `--previous <旧版输出目录>`，入口核对封存并复用相同原件与提取设置的曲线，版式更正还会复用科学记录。独立运行使用更新后的完整任务单从头计算。所有从原始信号算出的指标在结果记录内保存完整精度；不要手改已封存 Excel 或报告。

## 独立验收

从同一发布制品、原始请求、授权原件与答案开始，在两台不同 CPU 的真实 Windows 电脑的空目录独立运行。两端分别保存机器身份、读取与渲染环境和本机回执，留存试读与人工核对的实际证据。预先独立封存的期望观测、判断、名单、排序和证据页只在两边完成后解封。按 `verify`、`compare` 比对来源、发布、决定、数组、科学记录、实测版式和结果。首个差异含阶段和字段；进一步比对数组时可定位到进样、通道和点。改动枚举顺序、临界峰、并列、共洗脱和缺测应纳入验证。

Waters 模式另在获授权的完整 RAW 副本、仅含登记成员的副本和加入无关文件的副本上核对身份、实测函数、轴、信号和状态；在可写试验副本使用 MassLynx 打开、浏览、处理前后，重新计算登记成员清单。记录首个差异及受影响模式。只测 CSV 时资格严格限于数值导出。依报告版式要求人工复核图谱、标注及长文本。评价端在发布包外另存绑定完整发布摘要、两机配置、输入、期望与实际结果、文字/页码复核及覆盖范围的资格记录。本包初始状态为未取得真实双机资格。

