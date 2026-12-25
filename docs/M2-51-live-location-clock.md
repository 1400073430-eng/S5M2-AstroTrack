# M2-51：授权GPS、详细时钟和后台前台服务（v0.5）

## v0.4 实机复验（2026-12-25）
用户确认经过强制校准后启动。Windows 接收端连续 60.149 s：316/316 次轮询在线，0错误，298个新增包，0序号缺口，299个可见不同包均有GNSS时钟；时钟区间半宽中位4.461ms、P95 8.121ms、最大24.398ms。未采集/保存用户坐标，不是S52曝光同步认证。

## v0.5
- 先允许运行通知；勾选共享GPS后明确授予精确定位权限；在可见Activity完成六面与静置校准，再启动前台服务。通知显示运行中并提供停止；切换App和锁屏不主动中断，最长两小时后停止，需要重新校准。任务被划掉、用户停止、系统终止服务均不自动重启。设备省电/休眠仍可能中断，真实后台表现须在手机验收。
- 仅使用GPS_PROVIDER新鲜、非模拟定位，水平精度0–100m且发送时年龄≤5s；纬度、经度、WGS84椭球高、水平/垂直精度、UTC定位时间与单调时间，未授权/过期不传、不显示，不以手机方向代替相机外参。定位缺失时主机示意模型明确标为设定纬度。
- 系统、GNSS、网络UTC分别附单调锚点、读取夹窗；接收端公开本地相对单调钟区间和半宽，显示原始来源及相对系统时间差。网络/系统/GNSS时间不是独立绝对时钟认证。原始卫星GnssClock详项另见离线诊断。
- 用户主动勾选的定位只送入指定RFC1918内网地址；HTTP未加密，禁止公共Wi-Fi；精确数据只在运行内存和本机仪表盘（127.0.0.1）短暂显示，未外发、无持久化、无自动记录。停止或离线后清空界面。测试只含虚构坐标。
- 手机仍为仿真数据源，不控制真实S52；实际机身执行、星图校准、机内IBIS、真实曝光同步依然待验。

## 验收
CI执行原有12组纯Java校准门禁、Python/Node合成接口测试及Android APK构建。实际GPS是否可用、锁屏/切换App持续发送、停止后无数据须由用户安装v0.5后单独复验。

## 官方资料
- [Android Location](https://developer.android.com/reference/android/location/Location)
- [Android SystemClock](https://developer.android.com/reference/android/os/SystemClock)
- [Foreground service types](https://developer.android.com/develop/background-work/services/fgs/service-types)
- [Foreground service startup](https://developer.android.com/develop/background-work/services/fgs/launch)
