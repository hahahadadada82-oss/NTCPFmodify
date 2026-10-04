%% 1. 加载数据集
clear; clc;
img_dir = "E:\tensor_ALS\tensor_ALS_code\NTF_CP_fromphone\NTF_CP_extropolation_backup\coil20"; % 替换为你的实际文件夹路径
file_list = dir(fullfile(img_dir, '*.png')); % 支持 .png, .png, .bmp 等格式

num_samples = length(file_list); % 应为 1440
fprintf('找到 %d 张图片，正在构建 3 阶张量...\n', num_samples);

%% 2. 读取第一张图片确定分辨率 (H x W)
first_img = imread(fullfile(img_dir, file_list(1).name));
if size(first_img, 3) == 3
    first_img = rgb2gray(first_img); % 若是 RGB 转为灰度图
end
[img_h, img_w] = size(first_img);

%% 3. 初始化并构建 3 阶张量 X_3D (H x W x 1440)
X_3D = zeros(img_h, img_w, num_samples);
labels = zeros(num_samples, 1);

for i = 1:num_samples
    file_path = fullfile(img_dir, file_list(i).name);
    img = double(imread(file_path));
    
    if size(img, 3) == 3
        img = rgb2gray(img);
    end
    
    % 将单张 2D 图像放入 3 阶张量的第 i 个切片 (Mode-3 Slice)
    X_3D(:,:,i) = img;
    
    % 从文件名中解析类别标签 (COIL-20 命名规则通常为 obj1__0.png, obj2__10.png 等)
    % 例如提取 obj 后面的数字作为类别 label
    tokens = regexp(file_list(i).name, 'obj(\d+)_', 'tokens');
    if ~isempty(tokens)
        labels(i) = str2double(tokens{1}{1});
    end
end

% 归一化数据 (0~1 范围有利于张量分解求解收敛)
X_3D = X_3D / max(X_3D(:));

fprintf('成功生成 3 阶张量 X_3D，维度为: [%d x %d x %d]\n', size(X_3D,1), size(X_3D,2), size(X_3D,3));


%% 2. 直接对 3 阶图像张量进行 CP 分解
R = 20; % 设置 CP 秩 (Rank)
% 转换为 Tensor Toolbox 3 阶张量格式
X_tensor = double(tensor(X_3D));
s=size(X_tensor);
opt.isStore=1;
opt.xi=0.0001;
acc_her = zeros(18);
acc_1 = zeros(18);
acc_2 = zeros(18);
for i = 1:18
opt.U=randn(s(1),R);
opt.V=randn(s(2),R);
opt.W=randn(s(3),R);
initialset={opt.U,opt.V,opt.W};
[Uher,Vher,Wher,outher] = herBCD(X_tensor,R,opt);
opt.stepmethod='HFA';
opt.modify='E';
opt.projchoose='BF';
[~,U1,V1,W1,out1] = HalpernBCD(X_tensor,R,0,opt);
opt.stepmethod='HFB';
opt.modify='E';
opt.projchoose='BF';
[~,U2,V2,W2,out2] = HalpernBCD(X_tensor,R,0,opt);

%% 3. 根据空间因子构建每个像素的特征矩阵 (N_samples x R)
featuresher = Wher;
features1 = W1;
features2 = W2;

%% 4. 划分训练集/测试集 & 评估分类准确率
cv = cvpartition(labels, 'HoldOut', 0.3); % 70% 训练，30% 测试
X_train_her = featuresher(cv.training, :);
y_train_her = labels(cv.training);
X_test_her  = featuresher(cv.test, :);
y_test_her  = labels(cv.test);

X_train_1 = features1(cv.training, :);
y_train_1 = labels(cv.training);
X_test_1  = features1(cv.test, :);
y_test_1  = labels(cv.test);

X_train_2 = features2(cv.training, :);
y_train_2 = labels(cv.training);
X_test_2  = features2(cv.test, :);
y_test_2  = labels(cv.test);

% 使用 SVM 分类器进行训练与评估
model_her = fitcecoc(X_train_her, y_train_her);
y_pred_her = predict(model_her, X_test_her);
acc_her(i) = sum(y_pred_her == y_test_her) / length(y_test_her);
fprintf('3 阶 CP 分解 (Rank=%d) 分类准确率: %.2f%%\n', R, acc_her(i) * 100);

model_1 = fitcecoc(X_train_1, y_train_1);
y_pred_1 = predict(model_1, X_test_1);
acc_1(i) = sum(y_pred_1 == y_test_1) / length(y_test_1);
fprintf('3 阶 CP 分解 (Rank=%d) 分类准确率: %.2f%%\n', R, acc_1(i) * 100);

model_2 = fitcecoc(X_train_2, y_train_2);
y_pred_2 = predict(model_2, X_test_2);
acc_2(i) = sum(y_pred_2 == y_test_2) / length(y_test_2);
fprintf('3 阶 CP 分解 (Rank=%d) 分类准确率: %.2f%%\n', R, acc_2(i) * 100);
end

%{
Results: 30训练集，70测试集
找到 1440 张图片，正在构建 3 阶张量...
成功生成 3 阶张量 X_3D，维度为: [128 x 128 x 1440]
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 91.46%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.33%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.03%

找到 1440 张图片，正在构建 3 阶张量...
成功生成 3 阶张量 X_3D，维度为: [128 x 128 x 1440]
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 89.08%
3 阶 CP 分解 (Rank=20) 分类准确率: 97.02%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.33%

找到 1440 张图片，正在构建 3 阶张量...
成功生成 3 阶张量 X_3D，维度为: [128 x 128 x 1440]
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 90.27%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.83%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.93%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 84.61%
3 阶 CP 分解 (Rank=20) 分类准确率: 94.54%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.33%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 95.23%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.63%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.82%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 94.24%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.92%
3 阶 CP 分解 (Rank=20) 分类准确率: 97.62%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 91.16%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.33%
3 阶 CP 分解 (Rank=20) 分类准确率: 97.02%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 93.05%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.62%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.52%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 92.65%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.83%
3 阶 CP 分解 (Rank=20) 分类准确率: 97.72%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 90.27%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.73%
3 阶 CP 分解 (Rank=20) 分类准确率: 97.02%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 88.98%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.53%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.33%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 94.14%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.23%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.13%
herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 94.34%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.72%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.03%

herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 93.64%
3 阶 CP 分解 (Rank=20) 分类准确率: 95.73%
3 阶 CP 分解 (Rank=20) 分类准确率: 97.32%

herBCD done! 
HalpernBCD done! 
HalpernBCD done! 
3 阶 CP 分解 (Rank=20) 分类准确率: 92.65%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.62%
3 阶 CP 分解 (Rank=20) 分类准确率: 96.92%
%}


