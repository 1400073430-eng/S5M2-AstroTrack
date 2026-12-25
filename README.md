# S5M2 AstroTrack 天体追踪研究

以[《工程研究计划书 V1.4》](docs/plan-v1.4.md)为当前基线（保留[V1.3](docs/plan-v1.3.md)与[V1.2](docs/plan-v1.2.md)）。目标：参考宾得ASTROTRACER曝光能力，尽可能延长清晰单帧曝光，结合多帧配准堆栈获得高信噪比成片；当前为离线研究，未验证机内功能。

## 快速开始
Python 3.10+、NumPy。运行：
```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m astrotrack --output results
```
输出 24 个无噪声几何用例摘要、每个用例的采样轨迹 CSV。实测数据不得提交私人 GPS、序列号或个人信息。

## 当前阶段
- M0：公开接口证据清单见 docs/M0.md；G2 未证实，不开展硬件执行。
- M1：首批针孔投影、独立天球公式校验与刚体拟合；不是完整 240 组含噪验证。
- M2–M5：待实施；实际 Android HAL、RAW、机构参数和原机曝光同步均未验证。
- G1 尚未通过：本阶段仅测几何；模型、时序、执行联合预算尚无验收证据。

当前任务书见 docs/plan-v1.4.md；历史版本见 docs/plan-v1.3.md 及 docs/plan-v1.2.md；勘误见 docs/model.md。无相机固件、密钥、设备操作指令。

首轮实测报告：[M1-01 几何基线](docs/M1-01-results.md)。9/9 单元测试，24 项理想几何工况已执行；G1 仍未通过。

M1-02: [中心区域优化与残差报告](docs/M1-02-results.md)。运行 `python -m astrotrack.optimize`（SciPy）。14/24 理想工况满足中心 1/2 px 初筛；联合 G1 仍未通过。

M1-03: [240 组含噪星点试验](docs/M1-03-results.md)。`python -m astrotrack.noisy`。C/D 均 193/240 预测合格；风振误通过仍是阻塞。仅局部 PSF 和候选匹配，并非全图盲检。

M1-04: [三帧预拍一致性](docs/M1-04-results.md)。`python -m astrotrack.three_frame`，480 组对照中两帧73个误通过、三帧0个，同时减少31个原已达标样本。仅合成条件。

M1-05: [有限重拍与持续漂移反例](docs/M1-05-results.md)。`python -m astrotrack.retry`。600普通工况+48压力工况；重拍新增2个误通过，持续漂移会骗过三帧一致性门禁，暂不自动重拍。

E03-01: [拖影测量合成校准](docs/E03-01-results.md)。`python -m astrotrack.trail`。928次测量，1/1.5px误判率6.25%/16.41%，真实测量门禁未通过。

E03-02: [多短曝及竞争运动模型](docs/E03-02-results.md)。`python -m astrotrack.trail_compare`；非匀速检出提升，但1.5px组全数不确定，测量门禁仍未通过。

E03-03: [15+星点汇总](docs/E03-03-results.md)。`python -m astrotrack.trail_pool`（先生成E03-02结果）。48组对照、256颗新合成星；混合路径仍有误判，真实计量待验。

E03-04: [分时观测与轨迹直径](docs/E03-04-results.md)。`python -m astrotrack.timed_metrology`；210组，200Hz仍有缺采样漏检，未验证真实台架。

IBIS-SIM-01: [通用抽象执行需求](docs/IBIS-SIM-01-results.md)。`python -m astrotrack.actuator_demand`；54工况及24个像面行程需求，非真实机构参数。

IBIS-SIM-02: [非理想误差敏感度](docs/IBIS-SIM-02-results.md)。`python -m astrotrack.nonideal`；228主工况，168通过60失败，组合误差不可用单项通过替代。

IBIS-SIM-03: [多点计量与误差分离](docs/IBIS-SIM-03-results.md)。`python -m astrotrack.motion_metrology`；144数据集，288次分析，稳健估计显著降低离群点误差；观测空窗仍可能漏掉短脉冲。

IBIS-SIM-04: [连续轨迹条件上界](docs/IBIS-SIM-04-results.md)。`python -m astrotrack.trajectory_gate`；252组连续真值全落在合法证书范围内，108通过、96失败、48不确定；速度证书缺失不能判通过。

G1-SIM-01: [三项联合误差预算](docs/G1-SIM-01-results.md)。`python -m astrotrack.joint_budget`；288组采样模拟，80严格初筛通过；几何模型和示例执行误差仍限制目标。

PLAN-01: [离线曝光规划器 v0.1](docs/PLAN-01.md)。`python -m astrotrack.exposure_planner --dec 30 --focal 24`；支持预算、构图、候选曝光、天区采样及 JSON；40配置、560候选已验证。

PLAN-02: [符号压力与跨极几何](docs/PLAN-02.md)。规划器新增 `--signed-uncertainty`；109个候选对照，9个临界候选被符号压力拒绝，仍仅离线初筛。

PLAN-03: [14–500mm 曝光与行程需求](docs/PLAN-03.md)。规划器 v0.3 新增独立像面行程筛查，默认未知；98个去重工况、95单测，真实机构未验证。

M2-01: [手机—相机安装姿态离线标定](docs/M2-01.md)。`python -m astrotrack.pose_calibration`；200个数据集、1200次对照，500mm对参考姿态误差尤其敏感；实际手机和星图未验。

M2-02: [独立姿态参考和时长误差条件上界](docs/M2-02.md)。`python -m astrotrack.reference_bound`；1350工况，合法证书零错误放行，真实证书未取得。

M2-03: [单调时间与UTC离线桥接](docs/M2-03.md)。`python -m astrotrack.time_bridge --input evidence/M2-03-example.json`；1080案例，时源证书不真实仍可能漏检，未验证真实Android。

M2-04: [姿态/时间/独立星图配对校验](docs/M2-04.md)。`python -m astrotrack.pose_record --input evidence/M2-04-example.json`；680合成记录，160合法配对真值覆盖，实际采集未验证。

M2-05: [Android姿态记录器与离线导入](docs/M2-05.md)。`python -m astrotrack.android_import --input evidence/M2-05-raw-example.json`；原生记录器源码、360合成导入案例；Android实机未验。

M2-06: [多姿态批量安装角校准](docs/M2-06.md)。`python -m astrotrack.calibration_batch --input evidence/M2-06-example.json`；360批、1080焦段对照，真实参考与安装证书仍待验。

M2-07: [独立WCS到相机姿态](docs/M2-07.md)。安装 `requirements-wcs.txt` 后运行 `python -m astrotrack.wcs_pose --input evidence/M2-07-example.json`；168合成WCS对照、137单测，真实板解未验证。

M2-08: [本地Astrometry.net盲求解](docs/M2-08.md)。56合成图，38正确候选；24–100mm共36/36，200/500mm星表密度和误配仍限制。142单测通过。

M2-09: [长焦深星表与索引因子对照](docs/M2-09.md)。72组，深星条件200/500mm各18/18正确候选，145单测；真实曝光和光学参考待验。

M2-10: [长焦星图质量鲁棒性](docs/M2-10.md)。96合成图：82正确候选，12空白拒绝，2复合劣化检测不足；151单测，实际RAW未验证。

M2-11: [多尺度弱星检测与配对盲解](docs/M2-11.md)。72次求解，500mm复合劣化8/12→12/12，157单测；保留原检测器，真实数据待验。

M2-12: [双检测器候选质量筛选](docs/M2-12.md)。38图，21正确候选、11拒绝、6梯度热像素超时，162单测；仍无真实光学证书。

M2-13: [局部背景校正和孤立热像素抑制](docs/M2-13.md)。30图，17正确候选、13拒绝、0超时；历史6例超时变为明确拒绝，168单测，真实RAW待验。

M2-14: [真实巡天与S5M2 RAW读取](docs/M2-14.md)。3张DSS实测星图12/12参考一致，FITS原点修正后平均P90 1.453→0.197px；两份公开RW2像素解码成功，177单测；S5M2真实星空RAW与机构执行未验。

M2-15: [统一FITS坐标入口及历史回归](docs/M2-15.md)。134例，93→94正确或参考一致候选，无原通过降级；12真实巡天数值一致，180单测。实际S5M2天体跟踪未验。

M2-16: [RAW检测图到完整像素WCS](docs/M2-16.md)。两份实际RAW三尺度映射、72个WCS代数对照、18个合成姿态候选；186单测，真机姿态/执行待验。

M2-17: [曝光边缘和手机时钟条件配对](docs/M2-17.md)。276合成例，144正常真值覆盖；宽误差500mm超预算，共同虚假UTC证书不能自证，195单测，实机未验。

M2-18: [编码光曝光见证及行时序](docs/M2-18.md)。198合成样本，135正常全行覆盖，虚假脉冲/行证书反例，203单测。30ms保守全行时间预算超限；实机台架待验。

M2-19: [逐行曝光时长和中点分离](docs/M2-19.md)。294合成例，270正常真值覆盖；时长预算219→261/270，210单测。独立时长证书与实机行时序待验。

M2-20: [逐行曝光与跨行星点轨迹](docs/M2-20.md)。360合成案例/9000点，500mm中心行对齐后扫描质心差最大0.0675px，216单测；无实机IBIS验证。

M2-21: [逐行曝光三项联合预算](docs/M2-21.md)。1296候选、95半步复核、221单测；24mm/60秒非极区严格未过，真实机构范围未知。

V1.3: [三源姿态融合工程任务书](docs/plan-v1.3.md)。新增机内水平/陀螺姿态来源（公开可读性待验）、手机GPS/真北方向、星图精校准；独立G0-S与G2执行门禁，保留P+W降级方案。

M2-22: [机内姿态公开数据源](docs/M2-22.md)。原厂SDK公开LiveView水平仪字段已查明，3份真实S5M2 RW2及其内嵌JPEG均读出两轴角度和三轴加速度元数据；228单测。实时机身及精度未验。

M2-23: [三源姿态融合与降级](docs/M2-23.md)。288个合成真值、1152组合全覆盖；独立方位有助短焦，星图显著改善长焦；246单测，机内传感器外参与实际执行未验。

M2-24: [天顶自适应与完整曝光预算](docs/M2-24.md)。54姿态条件覆盖、486组曝光、9组加密复核；256单测。24mm/60s星图组仍受几何残差限制，实机未验证。

M2-25: [广角刚体下界与ROI优化](docs/M2-25.md)。216组、12组加密复核、265单测；24mm/60s赤纬0°原中心ROI下界1.623px，minimax1.766px；实机未验证。

M2-26: [优化曝光规划器](docs/M2-26.md)。96计划、576候选、64重点符号组合、278单测；区分100/50/25%画幅与真实机构未验。CLI `python -m astrotrack.optimized_planner --dec 30 --focal 24 --roi .25 --durations 15 30 60 --geometry-corners`。

M2-27: [测量证据与条件误差预算](docs/M2-27.md)。36合成同帧、28故障全拒绝、1080投影和108联合真值覆盖、290单测；无实机证书。CLI `python -m astrotrack.certified_planner --input evidence/M2-27-example.json`。

M2-28: [真实巡天星图压力测试](docs/M2-28.md)。48次盲解，梯度修复1/6→5/6，300单测；[真机采集及防抖互斥待验](docs/M2-28-capture.md)。

V1.4: [宾得对标与多帧堆栈路线](docs/plan-v1.4.md)。优先最长清晰单帧、总积分及有效画幅，K-1原厂参考表见 evidence/pentax-exposure-reference.json；不宣称S52达到该时长。

M2-29: [300秒宾得时长仿真对标](docs/M2-29.md)。36规划、375候选、24紧档目标复核、308单测；一般赤纬全幅未达标，200mm部分中心区域具条件性潜力。

V1.4 强制启用条件：三脚架固定，普通IBIS/OIS关闭，追踪与其他防抖模式互斥；异常停止及原厂恢复待实机独立验收。

M2-30: [多帧星点配准和堆栈](docs/M2-30.md)。144帧中129接受、15拒绝；20边界压力全拒绝，孔径SNR约3.65–4.16倍、319单测。仿真图可用 `python scripts/render_stack_comparison.py` 重建；真实相机未验。

M2-31: [单帧—总积分—堆栈规划](docs/M2-31.md)。1536假设计划、1112有合格候选，24计数/12噪声模拟、333单测；快门和Bulb限制纳入，未知实机触发不作承诺。

M2-32: [晴空混合曝光与有效积分](docs/M2-32.md)。144帧，曝光匹配PSF后129接受、15异常拒绝，345单测；默认晴空，不再模拟云层。`python scripts/render_sequence_stack.py` 生成对比和积分图。

M2-33: [同源数据离线全链路](docs/M2-33.md)。24/200/500mm三场景盲解→姿态→规划→模拟跟踪→堆栈3/3，12个异常/降级通过预定门禁；353单测。指定合成场景通过，实机及宾得同场未验。

M2-34: [持续通电热可靠性文献审查](docs/M2-34-thermal-review.md)。温升、暗电流与定位温漂列为THERM-G独立门禁；未知S52额定值，不作实机安全工作时间承诺。

M2-35: [机内风扇与热负荷定量敏感性](docs/M2-35-thermal-sensitivity.md)。12个假设工况、双步长及能量平衡检查；温升、暗电流、定位漂移、续航、寿命敏感性。实际S52额定、热与振动待验。

M2-36: [50mm仙女座曝光和温升](docs/M2-36-m31-thermal.md)。全幅10s、中心50% 36s、中心25% 88s为当前离线候选；热模型未标定，88s首张热敏感性需单独验收。

M2-37: [宾得300秒差距定位](docs/M2-37-pentax-gap.md)。50mm M31全幅理想几何残差12.841px；紧档中心18% 300秒、0.522px联合条件通过，5/7加密ROI通过，仍非真机结果。

M2-38: [多投影与非线性配准](docs/M2-38-projection-registration.md)。45组光学、216组配准、180重复、96裁切评估；三阶配准0.05px噪声下重复180/180 P95通过，300秒中心30%成片候选非实机验收。

M2-39: [APS-C半画幅300秒与PSF复原](docs/M2-39-apsc-psf.md)。128组时长符号评估、1500局部图仿真；26秒严格候选，300秒复原仍有损失，实际机身待验。

M2-40: [空间变化PSF长短曝光融合](docs/M2-40-psf-fusion.md)。8750组局部与27组拼接仿真；自适应抑噪及50%重叠空间PSF模型，5×60为本次整体最优，300秒单张仍独立待验。

M2-41: [全画幅优先与预拍反馈](docs/M2-41-star-feedback.md)。240组常规、30组系统误差、20组ROI对照；73组经独立验证采用，优质60秒训练基线300秒预测P95 0.135px（非曝光拖影）；全幅单帧300秒未验。

M2-42: [公开实测镜头参考与预拍](docs/M2-42-lens-reference.md)。80组几何、320预拍拟合、625星点图；S50 F1.4参考APS-C 300秒几何1.985px，非真机实测，真实镜头待确认。

M2-43: [松下L卡口镜头批量几何参考](docs/M2-43-lens-catalog.md)。15款66标定焦段1584组、7款20未标定焦段480针孔参考；M31无300秒全幅/APS-C最大1px通过，真实机身未验。

M2-44: [方向一、宾得准确分档与全曝光轨迹优化](docs/M2-44-direction-one.md)。282对标档（复用270、新增12）、26联合轨迹、96构图方向；24场景择新，仍需真机验收。方向二暂停。

M2-45: [手机、机内姿态、WCS与预拍联合](docs/M2-45-sensor-preshot-fusion.md)。684场景，396条件结果、288拒绝、250采用预拍，正常位置预测P95 2.009→0.152px；非实拍拖影，真实机身待验。

M2-46: [预拍像素检测与自动匹配](docs/M2-46-pixel-preshot.md)。80张合成原始图像、48组多分辨率；6000×4000明亮场景4/4反馈,P95 0.075px（位置预测非拖影），低分辨率回退，真机未验。

M2-47: [原始像素窗口精校准与采集时序](docs/M2-47-native-tiles.md)。三份公开S5M2 RW2、15窗口逐像素核验；80张合成图、48组对照，5倍预览窗口加全图降级决策10/16采用反馈，预测P95中位0.309px；真实星空及曝光见证待验。

M2-48: [手机时钟与曝光时序前置台架](docs/M2-48-phone-clock.md)。Android v0.2编译成功，新增GNSS、系统UTC、单调时钟、传感器回调诊断；8项合成单测通过。手机实测数据与相机曝光边缘见证待验。

M2-49: [手机—仿真实时局域网联调](docs/M2-49-live-lan.md)。Android v0.3编译、PC接收及仪表盘完成，六项HTTP/模型测试，5Hz合成60包，59组时钟夹窗；实际手机/Windows Wi-Fi已连通：连续60.193秒、增量298包零序号缺口、时钟夹窗半宽P95 14.61ms；实际相机曝光时序仍待验。

M2-50: [手机端强制前置校准](docs/M2-50-phone-calibration.md)。v0.4带六面覆盖、磁场一致性、3秒静置门禁，合成纯Java测试和APK构建通过；实际手机操作及相机外参、WCS、IBIS门禁待验。

M2-51: [授权GPS、详细时钟与后台服务](docs/M2-51-live-location-clock.md)。v0.4用户确认校准并连续60.149秒实测298新增包，无丢序；v0.5新增GPS与时钟显示、显式通知前台服务，实测锁屏60.077秒、288新包无丢序，GPS/海拔和三套时钟273/273可见样本；M31针孔仿真完成，锁屏时钟长尾与真实相机验收待做。

M2-52: [M42边缘几何轨迹优化](docs/M2-52-m42-minimax.md)。12条件几何对比、200组包围圆独立参考；50mm/60s同构图全幅4.415→3.166px，APS-C1.973→1.413px，实机未验。

M2-53: [松下五轴防抖公开证据与动态行程](docs/M2-53-ibis-public-evidence.md)。机构研究基线仍为X/Y/Roll；确认S5II官方加速度传感器算法来源，独立倾斜及实机行程未证。
