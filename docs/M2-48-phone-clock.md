# M2-48：手机时钟与曝光时序前置台架
日期：2026-12-25。用户已有手机，相机暂不假定可用。当前阶段只测手机时间基，不测或操控相机。Android记录器v0.2增加独立时钟测试页，原0.1姿态记录器保留。

## 手机操作（首轮120秒）
1. 下载安装本项目GitHub Actions构建的调试APK；若系统提示旧调试签名不匹配，先备份已保存的旧记录，不强制覆盖。打开AstroTrack应用，点击“手机时钟与GNSS测试”。
2. 允许本次前台精确定位（Android的GNSS权限要求），打开系统定位，在可安全静置且能接收卫星信号的位置测试。数据不保存经纬度、海拔、卫星编号、图片、设备ID或账号；没有互联网权限、后台服务和自动上传。
3. 点“开始120秒”，不要切换APP或锁屏。若卫星数据为0，仍可保存用于判断哪些时源缺失；可另行在开阔天空重试。时钟测试不需要相机。
4. 完成后按“保存时钟JSON”，由系统文件选择器保存 `astrotrack-phone-clock.json`，手动发回本对话。第一轮有足够信号再选300秒。记录含时间与随机会话ID，原始实测记录不提交公开仓库。

## 数据及验收
- Android [SensorEvent.timestamp](https://developer.android.com/reference/android/hardware/SensorEvent) 使用与elapsedRealtimeNanos相同的单调时间基；保留事件、回调时间及准确度状态。回调差不是事件精度。
- [SystemClock](https://developer.android.com/reference/android/os/SystemClock)：系统墙钟、API29+的GNSS UTC时钟和API33+的网络UTC时钟分别夹窗读取；不可用为null；没有主动网络请求。系统GNSS时间可能尚无定位，网络时间可能尚无同步；它们仍是同一手机内的时源，不代表独立真值。
- [Location](https://developer.android.com/reference/android/location/Location)：GPS定位回调只记录fix时间、elapsed realtime、回调时间、时间夹窗精度可用性和mock标记；不调用坐标字段。
- [GnssClock](https://developer.android.com/reference/android/location/GnssClock)：保留时间、完整偏差、小数偏差、闰秒、硬件钟不连续计数、可用时的单调时间关联及厂商报告的1σ不确定度。缺必要字段不填造，时钟重置分段，原始GNSS时间与Unix时间的历元转换在离线程序中使用整数纳秒，避免大数双精度损失。数据来自同一设备，不证明绝对UTC准确。
- 读入命令：`python -m astrotrack.phone_clock --input astrotrack-phone-clock.json --output phone-clock-diagnostic.json`。记录每种时源的缺失、异常、夹窗、间隔、相对时差和传感器回调延迟；同机源差作为一致性诊断，而非独立授时证书。
- M2-47的近轴60秒预拍→300秒外推相对时间初筛：50mm 49.37ms、200mm 12.34ms、500mm 4.94ms。实测应先报告60秒相对偏差分布、GNSS断续和手机事件间隔，不能仅凭系统时间显示或平均时差宣布通过。完整曝光还须独立曝光起止边缘见证、快门类型与传感器逐行时序；将这些与手机单调时间桥接后验收。实际相机时间未测，程序的calibration_ready始终为false。
- 本轮离线8项单测：稳定、缺闰秒、墙钟跳变、GNSS重置、mock定位、负延迟、格式错误、无独立参考，均验证诊断行为。暂无用户手机采集数据。

## 构建结果
[GitHub Actions #3](https://github.com/1400073430-eng/S5M2-AstroTrack/actions/runs/51794554301) 成功，源提交 8a2a637c091364a0d94c00cdc7ae2b6a1d63482d。调试APK来自该运行，ZIP SHA-256 `6c206bbc5e7eccf7af9cf0751adeb09c0326febd4ea3a4d64a78a2528e804342`，提取APK SHA-256 `4d4fcb253bc43767bb668b772fbfb5ff249f37950322ba3d441097190e2afd64`，ZIP完整性检查通过。尚无安装、实机运行或真实授时结果。不把编译成功当真机测试通过。
