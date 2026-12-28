# scripts

本目录包含复现实验矩阵、渲染图件和汇总结果的脚本。脚本通常需要在仓库根目录运行，并会依赖当前源码与 `evidence/` 输入：

```sh
python scripts/run_offline_chain.py --index path/to/astrometry-index
python scripts/render_stack_comparison.py
```

使用约定：

- 每个实验的参数、预期输出和结论应记录在对应的 `docs/` 文档中；可通过 [docs/INDEX.md](../docs/INDEX.md) 查找。
- 依赖分层见根目录 `requirements*.txt`；部分渲染脚本需要额外安装 `matplotlib`。
- 脚本输出到本地临时目录或明确指定的路径，不要把私人数据、未授权素材或本机绝对路径提交进仓库。
- 新增脚本请保持确定性（固定随机种子或显式传入参数），并在文档中给出可复跑命令。