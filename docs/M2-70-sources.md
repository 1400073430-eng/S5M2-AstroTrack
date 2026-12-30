# M2-70　边缘拖影的原始资料与算法索引

[仿真结论与复算](M2-70-edge.md)

本次以原厂说明书、公开专利全文、论文原文、作者页面和工程团队说明为主。检索覆盖相机光学防抖、图像传感器防抖、相机电子防抖、视频与静态照片、计算摄影和天文成像。下列为与本机问题相关的筛选结果，未穷尽各国专利同族、未公开厂商资料或所有语言。专利能说明设计思路，不能证明某个在售型号已经实现，也不能直接用其示例数值作本机参数。

## 优先阅读的相机厂商资料

|原始资料|定位和可借鉴的部分|本项目需要另外验证的部分|
|---|---|---|
|[松下 DC-S5M2 全说明书](https://eww.pavc.panasonic.co.jp/dscoi/DC-S5M2/pdf/DC-S5M2_DVQP2839_full_eng.pdf#page=866)|固件 3.0 补充页 F-62 至 F-63。视频模式下机身、镜头和电子防抖协同，标准和高档都涉及周边畸变校正，伴随视角或分辨率代价。|单张 RAW 没有多帧视频提供的时间采样。没有证据证明该视频功能可逆转静态长曝光的帧内拖影。|
|[松下 S-R70300 规格](https://help.na.panasonic.com/answers/features-and-specifications-lumix-lens-model-s-r70300/) · [镜头手册第 20 页](https://help.na.panasonic.com/wp-content/uploads/2023/02/SR70300_DVQX2162ZA_ENG_FRE_ESP_CHI_GER_ITA_RUS_TAI.pdf#page=20) · [S-R28200 手册](https://help.na.panasonic.com/wp-content/uploads/2024/04/SR28200_DVQX2479ZA_ENG_FRE_ESP.pdf)|两款镜头具备光学防抖。70–300 mm 原厂常规操作建议使用三脚架时关闭防抖开关。|镜头有 OIS 不能证明其能接收任意追星指令，或支持持续、单向、低速的光学补偿。|
|[松下 US9692976B2](https://patents.google.com/patent/US9692976B2/en)|图 4、5 和权利要求 1–2。镜头和机身按频段分工，通信相位延迟会降低补偿效果。|需测整条链的时间戳、延迟和实际像移。专利的通信频率不能当作本机 APU 刷新率。|
|[佳能 US12363433B2](https://patents.google.com/patent/US12363433B2)|实施例 1、图 7、9、10、权利要求 1–9。比较光学系统倾转、OIS 组偏心及机身平移在不同像高的像移灵敏度，平衡中心和周边两个方向的残差。|最值得验证的单张路线。必须标定每款镜头、焦距、对焦位置的二维像移响应，检验其是否能改变星间距离。|
|[佳能 US10244170B2](https://patents.google.com/patent/US10244170B2/en)|图 4 及相关讨论。桶形、枕形畸变改变局部倍率，防抖补偿可针对主体位置调整。|我们将中央矩形作为硬约束。选择边角作为唯一目标会损伤中心。|
|[佳能 US12754403B2](https://patents.google.com/patent/US12754403B2/en)|图 2A、2B。展示中心投影的角抖动像移和传感器平移后边缘残差。|包括光学结构设计，不能简单用软件改变现有镜头的投影。|
|[奥林巴斯 US10477108B2](https://patents.google.com/patent/US10477108B2/en)|图 1–5、14，权利要求 3–6。根据指定像高允许残差确定分段时长，校正各帧投影再合成。|原文针对机身姿态改变。固定三脚架下星空仍转动，须额外引入星轨模型。|
|[索尼 JP7166920B2 日文原文](https://patents.google.com/patent/JP7166920B2/ja)|图 14、21–23、26–27。结合镜头位置、姿态、行时序、畸变、曝光内光学校正和帧间坐标变换。|帧数取决于残余运动和读噪。示例中的八张、回中策略没有被移植。|
|[理光 PENTAX ASTROTRACER Type 3](https://www.ricoh-imaging.co.jp/english/support/digital/pdf/astrotracer-type3.pdf)|预拍星点运动用于正式跟踪，官方也说明了不同镜头的使用条件。|预拍能改进轨迹估计，全场仍可能有差动。|
|[天体跟踪 US20110285855A1](https://patents.google.com/patent/US20110285855A1/en)|图 2–4 涉及多星运动和目标位置。|可选择中央与外围星群分别评估，不能用被跟踪主体的清晰度代替整个视场。|

## 通用摄影、防抖和运动去模糊

|资料|可用的方法和限制|
|---|---|
|[Whyte 等，Non-uniform Deblurring for Shaken Images](https://www.robots.ox.ac.uk/~vgg/publications/2012/Whyte12/) · [CVPR 推导](https://www.robots.ox.ac.uk/~vgg/publications/2010/Whyte10/whyte10.pdf)|对曝光内一系列姿态积分，以位置相关的投影表示模糊。远景旋转模型适合星空，镜头畸变和正在移动的传感器还要单独建模。|
|[Joshi 等，Image Deblurring using Inertial Measurement Sensors](https://www.microsoft.com/en-us/research/publication/image-deblurring-using-inertial-measurement-sensors/)|曝光内同步惯导与图像约束联合估计模糊。与机身没有刚性连接的手持手机不能提供同等惯导。|
|[Karpenko 等，Digital Video Stabilization and Rolling Shutter Correction using Gyroscopes](https://graphics.stanford.edu/papers/stabilization/)|联合标定陀螺、相机和逐行曝光时间，按行改正滚动快门。具体快门模式需单独测量。|
|[Google，Pixel 2 融合防抖](https://research.google/blog/fused-video-stabilization-on-the-pixel-2-and-pixel-2-xl/)|融合陀螺和光学运动，以网格重映射处理空间变化，单独估计帧内模糊。视频稳定与星点形状分别验收。|
|[Li、Liu、Wang，DeepOIS](https://arxiv.org/abs/2101.11183)|陀螺运动与 OIS 后成像运动存在差异。预拍星点扣除机身位移后仍须考虑镜组。|
|[Yu 等，SensorFlow，WACV 2025](https://openaccess.thecvf.com/content/WACV2025/papers/Yu_SensorFlow_Sensor_and_Image_Fused_Video_Stabilization_WACV_2025_paper.pdf)|传感器先验加图像残余运动的两阶段方案。星空可用离散星点替代纹理光流，地景及热像素另行屏蔽。|
|[Yang 等，Gyro-based Neural Single Image Deblurring，CVPR 2025](https://openaccess.thecvf.com/content/CVPR2025/papers/Yang_Gyro-based_Neural_Single_Image_Deblurring_CVPR_2025_paper.pdf)|将陀螺误差估计纳入复原。普通自然图像数据上的表现不能外推到天文测光，弱星增删和位置偏差要单测。|
|[Agrawal、Raskar，CVPR 2009](https://www.merl.com/publications/TR2009-040)|比较延长曝光获得的信号收益与运动去卷积的噪声代价。|
|[Agrawal、Xu、Raskar，Invertible Motion Blur in Video](https://www.merl.com/publications/TR2009-051)|通过变化曝光时间互补匀速拖影的频率零点。空间变化和非匀速条件下须逐区域检查。|
|[Delbracio、Sapiro，Weighted Fourier Burst Accumulation](https://arxiv.org/abs/1505.02731)|局部频域加权，利用不同照片保留的不同细节。若相同方向的拖影重复出现，缺失的频带未必能补上。|
|[Google，手持多帧超分辨率](https://research.google/pubs/handheld-multi-frame-super-resolution/) · [Pixel 天文夜景](https://research.google/blog/astrophotography-with-night-sight-on-pixel-phones/)|多帧对齐、合成和噪声管理可借鉴。相机读出噪声、色彩阵列和等效像素尺度应分别建模。|

## 广角星场、测光和图像复原

|资料|可用的方法和限制|
|---|---|
|[Calabretta、Greisen，天球坐标与投影](https://arxiv.org/abs/astro-ph/0207413)|用天球到像面的投影关系处理视场不同位置，保持坐标和标定可追溯。|
|[Hickson、Richardson，漂移扫描曲率](https://arxiv.org/abs/astro-ph/9806303) · [Hickson，广视场跟踪 §2.2](https://arxiv.org/pdf/astro-ph/0106191#page=3)|广视场的轨迹曲率、非线性倍率和差动。论文中的光学中继是专用硬件。|
|[Pál、Bakos，Astrometry in Wide-field Surveys](https://arxiv.org/abs/astro-ph/0609658) · [STScI 畸变的表示](https://hst-docs.stsci.edu/drizzpac/chapter-4-astrometric-information-in-the-header/4-1-introduction)|多星匹配、高阶多项式和残差表。模型阶数须由留出的外围星点验证。|
|[Fruchter、Hook，Drizzle](https://arxiv.org/abs/astro-ph/9808087)|处理多帧错位与几何畸变、重建欠采样数据。不能仅靠配准逆转每帧内已有的拖影。|
|[Vereš 等，Trail Fitting](https://arxiv.org/abs/1209.6106) · [Fraser 等，TRIPPy](https://arxiv.org/abs/1604.00031)|用星点扩散函数与运动轨迹卷积，估算位置、拖线和通量。两篇主要验证测量，不等于证明照片细节已恢复。|
|[Lauer，Deconvolution With a Spatially-Variant PSF](https://arxiv.org/abs/astro-ph/0208247) · [La Camera 等，空间变化的天文去模糊](https://arxiv.org/abs/1505.01684)|随视场改变点扩散函数，分区、重叠处理并控制边界效应。有必要区分原本的彗差和额外运动模糊。|
|[Siril 反卷积说明](https://siril.readthedocs.io/en/stable/processing/deconvolution.html)|非盲 Richardson–Lucy、正则化与噪声控制。本文的五次迭代是离线对照设定。|
|[Zackay、Ofek，图像合成 I](https://arxiv.org/abs/1512.06872) · [II](https://arxiv.org/abs/1512.06879)|按各帧点扩散函数和噪声加权。第二篇的最优性证明带有背景噪声主导等条件。|
|[Millon 等，STARRED](https://arxiv.org/abs/2402.08725)|独立表示点源与延展目标，将成片恢复到有限分辨率。星点变圆不能证明 M31 的尘埃带或 M42 的云气结构也恢复正确。|
|[STScI 观测时间优化 §7.5](https://hst-docs.stsci.edu/acsihb/chapter-7-observing-techniques/7-5-a-road-map-for-optimizing-observations)|拆分总曝光的读噪与实际开销需要计入信噪比。未借用哈勃相机的数值参数。|

## 仍需补齐的镜头数据

对 70–300 mm 的五个焦点分别建立标定，明确无穷远对焦、实际光圈、机身姿态、变焦位置和校正状态。记录原生未去畸变的线性坐标、星场历元、镜头双轴位置、三路位置和每张快门的有效区间。只使用通过验证的同步只读接口。若没有确证的状态更新和授权信息，标记未知。先用中央和环形星群拟合静态畸变、局部光学点扩散函数，再按 OIS 位置估计不同像高的微分像移。用另一组方向、时间与星点作留出验证。没有跨镜组位置的数据时，这一附加光学自由度不可辨识。
