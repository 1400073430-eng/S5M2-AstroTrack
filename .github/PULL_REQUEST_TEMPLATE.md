## 改动说明

<!-- 一句话说明改了什么、为什么 -->

## 类型

- [ ] Bug 修复
- [ ] 模型/数值方法改进
- [ ] 新测试或可复现性改进
- [ ] 文档/仓库规范改进
- [ ] Android / live-lan 相关

## 复现与测试

```sh
python -m pip install -r requirements-wcs.txt
python -m unittest discover -s tests -v
```

- 测试结果：
- 如涉及盲解流程，是否安装/运行了 `requirements-plate.txt`：
- 如涉及合成/公开数据，是否已在 `docs/` 中记录命令、数据来源和限制：

## 检查清单

- [ ] 没有提交原厂固件、密钥、越权工具或设备写操作指令
- [ ] 没有提交私人 GPS、序列号、邮箱、本机绝对路径或未授权素材
- [ ] 没有篡改历史结果来让测试通过
- [ ] 已更新相关文档/索引（`docs/INDEX.md`）或在 PR 中说明无需更新