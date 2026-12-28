# results

本目录保存各阶段实验的**归档输出快照**（JSON/CSV），用于对照 `docs/` 中的记录和追踪数值变化。

- 这些文件是历史快照，不是测试 fixtures；`python -m unittest` 不依赖它们全部重新生成。
- 重新运行实验或修改模型后，先保留旧结果并把新结果放到新的文件/新文档中，避免覆盖旧结论。
- 大多数实验可通过对应 `scripts/run_*.py` 或 `python -m astrotrack.<module>` 重新生成；具体命令见 [docs/INDEX.md](../docs/INDEX.md) 和对应实验文档。
- 如新增真实设备输出，请先脱敏并确认不包含私人 GPS、序列号、设备识别信息或未授权素材。