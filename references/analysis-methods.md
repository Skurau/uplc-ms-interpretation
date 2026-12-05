# 批次科学方法

将已确认的方法写入任务的 `method`，或在方法附件中提供 `method_id`、`method_version`、`parameters`，由任务单的 `method_refs` 引用。以下数字只演示字段类型。实际值取自本批授权证据，RT 统一为 min，谱图的采集单位与检测器逐通道登记。确认的参数和答案均进入决定锁。

## 已知目标

```json
{"targets":[{"target_id":"P","primary_is":"IS","channel_id":"uv254","is_channel_id":"uv254","rt_window_min":[0.8,1.2],"is_rt_window_min":[1.8,2.2],"method_group":"M1","requested_wavelength_nm":254,"assignment_reference":"std#mixture-1"}]}
```

用标准品或其他获准参照建立目标、主内标的归属和适用范围。P 与 IS 的 UV 请求是整数波长，两个面积须来自同一实际 bin。MS 以各自 EIC 提取，极性和函数须相容。附加谱图写 `evidence_channels`，每项提供 `channel_id`、`role`、`rt_window_min`。已知目标模板的角色如 `target_pos_eic`、`target_neg_eic`、`sub_1_pos_eic`；有唯一实测峰和源扫描谱时程序取峰顶光谱。竞争峰逐一保留。定量主通道面积采用原始强度上的外端点线性基线梯形积分。对不适用的重叠、拖尾或人工分割，先按 [已知目标标准](known-target-standard.md) 核对边界，登记来源和更正后再定量。

需要按可靠阴性赋响应零值时，在目标的 `negative_evidence` 中登记 `method_capability_ref`、`coverage_basis_ref` 和要一起核对的 `additional_channels`（通道 ID 及 RT 窗）。有峰竞争或未建立检测能力的针保留待定。相对响应需要 `normalization.plate_members` 按物理板列出完整目标进样锚点，再提供 `qualification_reference`。同板按目标、主内标、检测器、方法组、定量通道、单位分组。

绝对校准使用获准的 `calibration` 类型 JSON 附件。`measurements` 每项有 `injection_id`、`sample_id`、`target_id`、`primary_is`、`yield`、`unit`（`%` 或 `1`）、`spectrum_reference`。目标方法的 `calibration` 定义 `source_id`、`compatibility_reference`、`model`（默认 `linear_intercept`）、接受的 `max_abs_residual`（无量纲产率）和 `validation_reference`。强制过零另给 `origin_reference`。程序按独立样品配对、保存系数、残差和有效范围，合格且在配对范围内才给正式收率。

## 理论筛查

```json
{"mass_groups":[{"substrate_ids":["S"],"structures":["P1","P2"],"ions":[{"channel_id":"pos101","polarity":"positive","adduct":"[M+H]+","theoretical_mz":101.036,"rt_window_min":[0.8,1.2]},{"channel_id":"neg99","polarity":"negative","adduct":"[M-H]-","theoretical_mz":99.021,"rt_window_min":[0.8,1.2]}]}],"sample_blank_fold":3}
```

`mass_groups` 中每项对应待核查的实际通道组合。每套组合逐一登记全部相容结构和适用底物。低分辨全扫描用 `acquisition: "waters_nominal"` 并核实名义中心及 ±0.5 m/z 窗。单极性任务需明确批准 `single_polarity_rule: "both_methods_unique"`。Waters SIR/MRM 另核对实际跃迁。原始与峰形复核法先各自配对，再检查两法是否在相同通道找到同一候选。确认的 `sample_blank_fold` 比较峰形复核法的实际面积；所有可用匹配方法空白和无催化剂反应对照分别输出。缺匹配空白时原配对仍可达标。

若指定 `compare_conditions: true`，登记下节的可比性、内标与阈值，并按峰形复核面积各极性分别比较。只在完整可比条件、可用空白且达到 `min_leader_fold` 时推选最高响应针。科学基线 `dual-polarity-candidates-v4`、`same-injection-dual-method-v1` 已随包冻结，[回归代码](../scripts/methods/v4/tests/test_candidate_methods.py) 与 [峰形参数](../scripts/methods/v4/scripts/candidate_methods.py) 均在本包。原始、峰形、通道匹配及积分模块的原字节哈希随发布清单核对；上游 1.1.0 标签须另由维护者登记。

## 未知峰追踪和比较

```json
{"method_group":"M1","channels":["pos101"],"rt_window_min":[0.2,3.0],"rt_tolerance_min":0.03,"mz_tolerance":0.3,"uv_similarity":0.98,"raw_area_comparability_ref":"conditions#injection-protocol","fold_limits":[0.5,2.0]}
```

逐针登记实际方法、底物与可比较因素。没有逐针方法编号时，仅可在已经确认通用同一方法的范围提供 `method_group`。用 `rt_alignment: {"offset_min":0.01,"reference":"std#anchor"}` 登记针内参照 RT 减参考 RT。代表离子部分检索需 `representative_ions_only`、`coverage_confirmation` 和逐针 `unsearched_ranges`。参照物可用 `references` 列出 `reference_id`、`channel_id`、`rt_window_min`。只有单波长 UV 及近似 RT 时保留单针线索。多针近邻匹配必须成对一致，链式或一对多保留歧义。

`normalizers` 按分析通道登记 `primary_is`、`channel_id` 和 `rt_window_min`。无内标时需有原面积可比依据。进样的 `comparison_set`、`preparation_id`、`injection_volume_ul`、`dilution_factor` 参与可比性核查，原单位保留。有多个未定义配对的反应或技术重复时保留逐针记录，暂缓推断倍数。存在本批验证的 LOD/LOQ 时，按通道分别在 `lod`、`loq` 中填 `value`、`unit` 及 `validation_reference`。用 LOD 判出现或消失还须 `capability_reference`。相对丰度不作为产率。

## 结构、分离与回查

单独请求任务 4 时在 `method.tracking` 提供上述任务 3 方法。采用用户确认的候选清单，`candidate_source_id` 指向 `candidate_list` 类型 JSON，`approved_candidates` 将源 `candidate_id` 映射到确认来源。每一候选有 `candidate_id`、`smiles`、`support`、`conflicts`、`discriminator`，以及 `group_id` 或 `observation`。后者使用逻辑 `injection_id`、`channel_id`、`apex_coordinate: {"kind":"point_index","value":201}` 精确绑定。可登记 `expected_ions`（`mz`、`polarity` 用 `+` 或 `-`、`tolerance_mz`）。本包不默认自动生成结构或执行实时检索。

`literature_source_id` 指向批次授权的 `literature_snapshot` 文件。`records` 按候选给出检索式 `query`、`date`、`database`、`hits`、`basis`、最近先例、`compound_precedent`、`transformation_precedent` 和 `professional_database`。`novelty_rules` 显式把“化合物先例状态|转化先例状态”映射到 `high`、`medium`、`low`。没有规则时保留待评。分离规则在 `isolation` 登记 `min_area`、`min_resolution`、`min_amount_mg`；实际物料记录在针的 `available_amount_mg`。邻峰按基线积分宽度算分离度，无邻峰时需注明完整覆盖和独立依据 `isolated_trace_basis`。样品选择、暂不可分离及并列名次保留依据。

确认后的鉴定附件用 `feedback_source_id` 指向 `other_authorized` 类型 JSON，`identifications` 登记候选、观测、样品或馏分、实测结构、方法、来源、日期。授权的历史 `history_source_ids` 每项应为 `history` 来源，`observations` 给出方法、通道、相对内标 RT、实测 m/z 及可用 UV 谱；当前进样给出相应的 `history_is_rt_min`。方法中冻结 `history_rt_tolerance_min`、`history_mz_tolerance` 和有 UV 时的 `history_uv_similarity`。回查匹配仅列候选。科学更正通过入口建立新修订并重算。
