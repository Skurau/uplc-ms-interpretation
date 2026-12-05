# 任务单、授权材料与曲线

从 `assets/task-sheet.template.json` 起草任务单。保留用户原始声明。每台机器从同一份声明、明确授权的文件、原始采集和独立保存的答复重新执行入口。只有实际根目录及输出路径随现场改变。

## 填写任务单

- `schema_version` 为 `2.0.0`。填写稳定的 `batch_id`、分析修订 `revision`、发布清单中的 `release_id` 和完整 `sha256`。直接提交任务单时令 `original_request` 为 null。另附原指令时登记独立 UTF-8 文本文件或 Markdown 文件、逻辑根、相对路径和原始字节摘要。
- 每项任务填写 `task_id`、实际研究问题 `research_question`、作用范围 `scope` 与 `source_ids`。批次范围写 `{"batch_id":"实际批号"}`。材料表中的 `root_id` 由使用者绑定到现场目录，`relative_path` 必须在该根目录内。可用 `Get-FileHash -Algorithm SHA256` 核实普通附件的字节摘要；填写小写十六进制。RAW 目录使用下面的登记成员摘要。
- 每针填写逻辑进样 ID、采集 ID、样品 ID、采集来源 ID、角色、条件和样品映射依据 `mapping_ref`。同一针可供多个任务共用。区分板与独立样品，已知时填 `plate_id`、`well_id`、带 UTC 偏移的 `acquisition_time`。整批显式显示顺序用逐针 `display_order`，所有针的序位须唯一。
- 角色使用 `target`、`standard`、`analytical_blank`、`reaction_control`、`wash` 或 `other`。已知同一样品的技术复进样可填 `technical_repeat_group`；独立平行反应各填 `independent_reaction_id`。同一样品存在多个未区分的候选时，入口按稳定题号要求明确选用进样。有记录时可直接在每个候选上填写布尔 `selected` 与 `selection_ref`。角色、条件、纳入依据都保留。
- `mapping_ref`、`reference`、`selection_ref` 可用 `来源ID#工作表/行或页`、`{"source_id":"来源ID","locator":"定位"}`。在原始结构化声明中直接给出的事实可引用 `task_sheet#字段或位置`。另附原文可引用 `original_request#位置`。
- 条件字段可保存字符串、数值或 `{"value":2.0,"unit":"mL"}`。体积、质量、物质的量和物质的量浓度所支持的常见单位会在生成条件身份时换算为 L、g、mol、mol/L；其余单位按实际声明区分。方法要求单位可比时应先核对并写明换算。

## 方法与预检

复用方法时在 `method_refs` 登记 `scope`、`method_id`、`method_version` 与 `attachment_source_id`。附件为 `method_attachment` 的 JSON，顶层登记相同 ID、版本与 `parameters` 对象。使用包内登记方法时 `attachment_source_id` 为 null。整批方法或任务级方法按作用范围匹配。不同目标或通道的参数在该任务方法内分别登记。任务单直接给出的批次方法可放在 `tasks[].method`；写清方法标识、版本、实际参数与来源。方法和任务单都参与重新计算。

已登记通用方法时，`tasks[].method` 可补充该方法尚未给出的本批目标、离子或通道。嵌套对象逐字段合并，列表保留原始顺序。若同一字段两处声明的值不同，预检指出冲突字段；变更已批准参数时须提供经确认的新方法版本。

若新方法需要代表进样，设置 `requires_representative: true`。预先指定的代表进样登记在任务单 `representative_injections`。如已有批准的分层规则，可在方法中填写 `representative_rule`，例如 `{"id":"stratified-stable-v1","stratify_by":["plate_id"],"count_per_stratum":1}`。程序在最终选定的目标针内分层，按稳定进样 ID 决胜。无预先指定项或可用规则时，程序生成选择题。以代表谱图核对参数，把确认的参数、来源和选择作为新输入后再冻结。

方法的 `questions` 可声明目标或通道专属的选项。以下是示例方法题，实际离子、来源、单位和作用范围由本批方法定义。

```json
{
  "field": "primary_is",
  "scope": {"injection_id": "I01", "target_id": "target-A"},
  "prompt": "本针该目标使用哪个已核对的内标？",
  "options": [
    {"value": "IS-A", "unit": null, "reference": "standards#row4"},
    {"value": "IS-B", "unit": null, "reference": "standards#row5"}
  ]
}
```

有依赖的题可加 `when`，例如 `{"field":"quant_detector","equals":"UV"}`，在相同范围的前题已答后产生。授权方法可定义 `custom` 的 `type`（`number`、`integer`、`string`）、`unit`、数值 `min/max` 或文本 `allowed`。自填答案另附来源。每道题读取本端生成的 `question_id` 与完整 `scope`；选择预设时抄录 `option_id`。预先指定的积分边界登记在 `boundary_overrides`，使用明确扫描/点坐标或 s、min，并指定进样、通道和来源。冻结前所有必答问题都应唯一消费。不要把上一轮程序输出的边界、代表进样或派生阈值转录成用户声明。

### 科学参数的续办

缺少整套方法时，预检产生 `supply_task_method` 题。答复用 `mode: "custom"`，`value` 填含 `method_id`、`method_version` 与本批科学参数的对象；`reference` 指定授权来源。程序再次运行会据此核实该任务还缺哪些值。对 `science.*` 科学参数题，保留原题号、完整范围、实际值、单位与来源；同一针的不同目标或不同任务可各有独立问题。RT 窗和 RT 容差用 `min`，质量容差用 `m/z`，无量纲倍数或相似度用 `1`，文本和结构化清单的单位填 null。单位或范围错误时，程序保留对应诊断和题号。原始声明保持可重建，生效答案写入本端决定锁。缺附件或授权、摘要不匹配时按来源诊断处理。

## 数值导出

入口内置 UTF-8 逗号分隔长表读取器。每个 `trace_export` 文件对应一次采集。必需列为 `rt_min,intensity`，可选列为 `channel_id,function_id,detector,polarity,unit,scan_index,observed_mz,center_mz,wavelength_nm`。表中每行是某一物理通道上的一个采样点；通道元数据在同一通道内固定。导出只含一个通道时可省略 `channel_id`，其标识为 `single`。其他导出格式先在授权范围内核对列名、轴、单位、转换和覆盖来源，再用受支持格式提交。保存原文件与转换依据。

```csv
rt_min,intensity,channel_id,function_id,detector,polarity,unit,scan_index
0.50,20,EIC-100,F1,MS,positive,counts,310
0.51,,EIC-100,F1,MS,positive,counts,311
0.52,24,EIC-100,F1,MS,positive,counts,312
```

仅在确有仪器扫描号时提供 `scan_index`。省略该列时按文件内每通道的数据行从 1 分配 `point_index`，早于排序或选窗；含缺测的行仍占一位。空串、`NA`、`null` 指缺测。保留原文件；每个缺测、NaN、正无穷、负无穷在 `missing_records` 中分别登记类别、列、原始行号和坐标，对应数组位置保存 null。无法积分的区段由科学处理保留相应状态。覆盖仅限实际导出的函数、离子和波长。

## 更正时的峰与峰组身份

使用经核实的本机旧版和本次新结果做身份追踪。峰顶坐标、进样、物理通道和检测方法均未变时沿用峰 ID。峰顶移动时，只有在同一进样、同一物理通道、同一找峰方法和坐标类型内，两个峰顶互落对方原始积分窗，且双方唯一匹配，才自动记录替换。峰组按可追溯的成员峰对应判断。竞争匹配保留为旧对象移除、新对象加入；RT 接近不能单独建立对应。

已有审阅证据时，可在任务单 `correction.lineage` 显式登记拆分、合并或替换，例如 `{"object_namespace":"peak_id","old_object_ids":["旧峰完整ID"],"new_object_ids":["新峰1完整ID","新峰2完整ID"],"source_ref":"confirmation#第3行","basis":"核对同针原始扫描，确认两个峰顶和共同切点"}`。峰组使用 `group_id`。程序核对引用对象、范围和集合，保留旧版、新版、对应依据和来源。记录属于本机修订审计。

## Waters 身份

`waters_manifest(path)` 返回 `sha256`、`registered` 和 `audit`。本版识别根层的 `_FUNC###.DAT/.IDX/.STS`、`_CHRO###.DAT`、`_FUNCTNS.INF`、`_HEADER.TXT`、`_CHROMS.INF`、`_INLET.INF`、`_EXTERN.INF`，忽略成员名大小写。登记名按大写 ASCII 排序，采用独立契约 `digest("raw-members", [{"name":..., "bytes":..., "sha256":...}, ...])`。额外成员单列本机审计。身份核对与读取资格分别验收，RAW 科学读取只能依赖通过比对的登记成员。
