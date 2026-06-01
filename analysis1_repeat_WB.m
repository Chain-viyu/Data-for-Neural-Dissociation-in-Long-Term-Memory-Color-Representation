%% 处理数据与数据准入
clc
clear
% 指定包含MAT文件的文件夹路径
Exp = 'WB';

RootPath = ['D:\学习\科研\24-Research Papers\2401-王辰宇陈治宇-Memory color on Displays\Data\' ...
    'Exp 3_data\'];
DataPath = strcat(RootPath,Exp);
savePath = strcat(RootPath,'CorrectData_repeat_',Exp);

% 获取文件夹中所有MAT文件的列表
DataFileList = dir(fullfile(DataPath, '*.mat'));

%获取文件个数（被试数量）
n=length(DataFileList);

%初始化空数组用于存储数据，物体序号+LCh+时间+打分+RGB+Lab，
% OrgData=zeros(length(load(fullfile(DataPath, DataFileList(1).name)).sort_Data),9,n); 

% 循环遍历MAT文件列表
for i = 1:n
    % 构造MAT文件的完整路径
    DataFilePath = fullfile(DataPath, DataFileList(i).name);

    % 使用load函数加载MAT文件中的数据
    Data = load(DataFilePath);

    % 将mat文件中的数据导入到对应数组中
    OrgData(:,:,i) = Data.sort_all_data;
end

all_withback = OrgData;
for i = 1:size(all_withback, 3)
    OrgData(:, 1, i) = all_withback(:,1,i); % 序号
    OrgData(:, 5, i) = all_withback(:,5,i); % 时间
    OrgData(:, 6, i) = all_withback(:,4,i); % 打分
    OrgData(:, 10, i) = 50*ones(size(all_withback,1),1); % L = 50
    OrgData(:, 11:12, i) = all_withback(:,2:3,i); % ab
    OrgData(:, 2:4, i) = lab2lch(OrgData(:,10:12,i)); % LCh
    OrgData(:, 7:9, i) = lab2rgb(OrgData(:,10:12,i), 'ColorSpace','adobe-rgb-1998');
end

% function [Evaluation] = getEvaluation(OrgDate)
a = OrgData;

[NumObject,~,NumObserver]=size(a); %计算数组a的一维和三维数
SubjectData = a;
k = 6; % #5 Score
score=a(:,k,:);%取数组a中的打分值，LCH实验中需修改k值，取lch值根据实际文件修改k-1，k-2等

Time1=zeros(NumObserver,NumObject/2); %初始化
Score1=zeros(NumObserver,NumObject/2);
IntraDE76=zeros(NumObserver,NumObject/2);
InterDE76=zeros(NumObserver,NumObject/2);


% 准入规则: (1) Score < 0; (2) Chromaticity < 2 SD; (3) 1 >= RGB >= 0;

% 将小于0的所有RGB替换为 0
RGB_to_replace = SubjectData(:, 7, :) <= 0;
for i = 1:size(SubjectData, 3)
    SubjectData(RGB_to_replace(:, :, i), 7, i) = 0;
end

RGB_to_replace = SubjectData(:, 8, :) <= 0;
for i = 1:size(SubjectData, 3)
    SubjectData(RGB_to_replace(:, :, i), 8, i) = 0;
end

RGB_to_replace = SubjectData(:, 9, :) <= 0;
for i = 1:size(SubjectData, 3)
    SubjectData(RGB_to_replace(:, :, i), 9, i) = 0;
end

% 将大于1的所有RGB替换为 1
RGB_to_replace = SubjectData(:, 7, :) >= 1;
for i = 1:size(SubjectData, 3)
    SubjectData(RGB_to_replace(:, :, i), 7, i) = 1;
end

RGB_to_replace = SubjectData(:, 8, :) >= 1;
for i = 1:size(SubjectData, 3)
    SubjectData(RGB_to_replace(:, :, i), 8, i) = 1;
end

RGB_to_replace = SubjectData(:, 9, :) >= 1;
for i = 1:size(SubjectData, 3)
    SubjectData(RGB_to_replace(:, :, i), 9, i) = 1;
end

% 基于实际RGB值计算实际Lab值
OriRGB = SubjectData(:, 7:9, :); 
for i = 1:size(OriRGB, 3)
    SubjectData(:, 10:12, i) = rgb2lab(OriRGB(:,:,i), 'ColorSpace','adobe-rgb-1998');  % Lab From RGB
    SubjectData(:, 2:4, i) = lab2lch(SubjectData(:, 10:12, i));
end

% 再次设定 L 均为 50（计算 variability）
SubjectData(:, 2, :) = 50*ones(size(SubjectData(:, 1, :))); % L = 50
SubjectData(:, 10, :) = 50*ones(size(SubjectData(:, 1, :))); % L = 50

% Find the Mean & SD of Memory Colour
result = cell(NumObject/2, 1);  % 创建一个cell数组，用于存储分割后的矩阵

% (1) 找到打分小于 0 的行
rows_to_replace = SubjectData(:, k, :) < 0;
% 将符合条件的行的所有元素替换为 NaN
for i = 1:size(SubjectData, 3)
    SubjectData(rows_to_replace(:, :, i), 2:12, i) = NaN;
end
DeleteNum(1,1) = length(find(isnan(SubjectData)))/11; %计算删除的数据数

for i = 1:NumObject/2
    object = i; % 物体序号从 1 开始
    DataOfObject = SubjectData(SubjectData(:, 1) == object, :, :);  % 根据数值筛选矩阵行
    Lab = DataOfObject(:,10:12,:);
    LAB = reshape(reshape(Lab,2,[])',3,[])';
    M = mean(LAB,1,'omitnan');
    Delta = pdist2(LAB, M);
    SD = mean(Delta,'all','omitnan');
    All(object,:) = [M, SD, Delta'];
    DeltaCheck = Delta - 2*SD;
    AddCheck = reshape(reshape(DeltaCheck,[],2)',2,1,[]);
    SubjectData(2*i-1:2*i, 13, :) = AddCheck;
    result{object} = DataOfObject;
end

% (2) 找到色差大于 2 SD 的行 
rows_to_replace = SubjectData(:, 13, :) > 0;
% 将符合条件的行的所有元素替换为 NaN
for i = 1:size(SubjectData, 3)
    SubjectData(rows_to_replace(:, :, i), 2:13, i) = NaN;
end
DeleteNum(1,3) = length(find(isnan(SubjectData)))/12; %计算删除的数据数
DeleteNum(1,2) = DeleteNum(1,3) - DeleteNum(1,1);

time=SubjectData(:,k-1,:); %取数组b中的时间值

% 将数据重新排序，三维表示物体，ObjectData 为重排后的数组，time1和score1存储每个人每个物体的时间、打分平均值
%  ObjectData = [#1~5 LabCh; #6~8 RGB]
ObjectData = zeros(2*NumObserver, 8, NumObject/2); % ObjectData 为重新排列后的数组，初始化
for i=1:NumObject/2
    for j=1:NumObserver
        ObjectData(2*j-1:2*j,:,i)=[SubjectData(2*i-1:2*i,10:12,j),SubjectData(2*i-1:2*i,3:4,j),SubjectData(2*i-1:2*i,7:9,j)];
        OriObjectData(2*j-1:2*j,:,i)=[OrgData(2*i-1:2*i,10:12,j),OrgData(2*i-1:2*i,3:4,j),OrgData(2*i-1:2*i,7:9,j)];
        Time1(j,i)=mean(time(2*i-1:2*i,:,j),'omitnan');
        Score1(j,i)=mean(score(2*i-1:2*i,:,j));
    end
end

mean_score=mean(Score1)';
mean_time=mean(Time1,'omitnan')';

% intra 单次实验内intra
for i=1:NumObject/2 %三维
    mean1=zeros(NumObserver,3);
    for j=1:NumObserver %行
        mean1(j,1:3)=mean(ObjectData(2*j-1:2*j,1:3,i));
        IntraDE76(j,i)=pdist2(mean1(j,1:3),ObjectData(2*j,1:3,i));
        IntraDEC(j,i)=pdist2(mean1(j,2:3),ObjectData(2*j,2:3,i));
        IntraDE00(j,i)=de2000(mean1(j,1:3),ObjectData(2*j,1:3,i));
        % 整理每次试验均值
        LabChRGB(j,:,i) = mean(ObjectData(2*j-1:2*j,:,i),'omitnan');
        OriLabCh(j,:,i) = mean(OriObjectData(2*j-1:2*j,1:5,i),'omitnan');
    end
end
mean_intra_DE76 = mean(IntraDE76,'omitnan')';
mean_intra_DEC = mean(IntraDEC,'omitnan')';
mean_intra_DE00 = mean(IntraDE00,'omitnan')';

%inter
for i=1:NumObject/2 %三维
    all_mean=mean(ObjectData(:,1:3,i),'omitnan');
    mean1=zeros(NumObserver,3);
    for j=1:NumObserver %行
        mean1(j,1:3)=mean(ObjectData(2*j-1:2*j,1:3,i),'omitnan');
        InterDE76(j,i)=pdist2(mean1(j,1:3),all_mean);
        InterDEC(j,i)=pdist2(mean1(j,2:3),all_mean(1,2:3));
        InterDE00(j,i)=de2000(mean1(j,1:3),all_mean);
    end
end
mean_inter_DE76 = mean(InterDE76,'omitnan')';
mean_inter_DEC = mean(InterDEC,'omitnan')';
mean_inter_DE00 = mean(InterDE00,'omitnan')';

% 平均结果
Evaluation = [mean_inter_DE76, mean_inter_DEC, mean_inter_DE00, ...
              mean_intra_DE76, mean_intra_DEC, mean_intra_DE00, ...
              mean_time, mean_score];

save(savePath,"Evaluation", 'InterDE00', 'InterDE76', 'InterDEC', ...
    'IntraDE00', 'IntraDE76', 'IntraDEC', "LabChRGB", 'ObjectData', 'Score1', 'Time1')

%% 绘图

% 每次试验取均值所得，比较原始LabCh与实际LabCh的差异
figure('Name','Chromaticity a*b* in Color Block Adjustment Exp')
parfor object = 1:NumObject/2
    subplot(4,5,object)
    plot(LabChRGB(:,2,object),LabChRGB(:,3,object),'*');
    xlim([-128 128]) % a*
    ylim([-128 128]) % b*
    title(strcat('#', num2str(object)));
    xlabel('a*')
    ylabel('b*')
    hold on
    plot(OriLabCh(:,2,object),OriLabCh(:,3,object),'o');
    hold on
end
set(gcf,'units','normalized','outerposition',[0 0 1 1]) 

figure('Name','Chromaticity C*h in Color Block Adjustment Exp')
parfor object = 1:NumObject/2
    subplot(4,5,object)
    plot(LabChRGB(:,4,object),LabChRGB(:,5,object),'*');
    xlim([0 133]) % C*
    ylim([0 360]) % h*
    title(strcat('#', num2str(object)));
    xlabel('C*')
    ylabel('h*')
    hold on
    plot(OriLabCh(:,4,object),OriLabCh(:,5,object),'o');
    hold on
end
set(gcf,'units','normalized','outerposition',[0 0 1 1]) 

% 所有试验结果，比较原始LabCh与实际LabCh的差异
figure('Name','Chromaticity a*b* in Color Block Adjustment Exp (All Trails)')
parfor object = 1:NumObject/2
    subplot(4,5,object)
    plot(ObjectData(:,2,object),ObjectData(:,3,object),'*');
    xlim([-128 128]) % a*
    ylim([-128 128]) % b*
    title(strcat('#', num2str(object)));
    xlabel('a*')
    ylabel('b*')
    hold on
    plot(OriObjectData(:,2,object),OriObjectData(:,3,object),'o');
    hold on
end
set(gcf,'units','normalized','outerposition',[0 0 1 1]) 

figure('Name','Chromaticity C*h in Color Block Adjustment Exp (All Trails)')
parfor object = 1:NumObject/2
    subplot(4,5,object)
    plot(ObjectData(:,4,object),ObjectData(:,5,object),'*');
    xlim([0 133]) % C*
    ylim([0 360]) % h*
    title(strcat('#', num2str(object)));
    xlabel('C*')
    ylabel('h*')
    hold on
    plot(OriObjectData(:,4,object),OriObjectData(:,5,object),'o');
    hold on
end
set(gcf,'units','normalized','outerposition',[0 0 1 1]) 
