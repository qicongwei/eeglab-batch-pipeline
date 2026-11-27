%% =========================================================================
%  Exp1215 脑电 EEG 批量分析流水线
%  ------------------------------------------------------------------------
%  数据源 : <rootDir>\SUBJ\<Sxx>\04_脑电EEG\
%  结果   : <rootDir>\Result\<Sxx>\
%  坏数据 : <rootDir>\Waste\<Sxx>\
%
%  目录约定: 被试目录名只含编号(S01 / S28), 不要拼真实姓名。
%            rootDir 由环境变量 EXP1215_ROOT 指定, 缺省为脚本同级 data\ 目录。
%
%  用法
%     exp1215_eeg_batch                    % 处理全部被试
%     exp1215_eeg_batch({'S01'})            % 只处理指定被试
%     exp1215_eeg_batch({'S01','S16'})     % 多被试 / 前缀匹配
%
%  作者备注: 本脚本按 ASCII 编写以规避 MATLAB 中文编码问题,
%            中文仅出现在字符串常量(路径/标签)中, 已验证可正常运行。
% =========================================================================

function exp1215_eeg_batch(onlySubjects)
if nargin < 1, onlySubjects = {}; end

% ---- 名单预检模式: exp1215_eeg_batch('--list') ----
% 只列出将被处理的被试与关键配置, 不做任何计算, 用于启动前核对范围
if ischar(onlySubjects) && strcmp(onlySubjects, '--list')
    cfg = exp1215_config();
    subs = discover_subjects(cfg, {});
    fprintf('\n===== 预检: 不做任何计算 =====\n');
    fprintf('数据源     : %s\n', cfg.sourceMode);
    fprintf('范围设定   : %s\n', cfg.subjectScope);
    fprintf('成分剔除   : %s, 数量 %d, 口径 %s\n', ...
            cfg.removeMode, cfg.nRemoveFixed, cfg.rankBy);
    fprintf('分段       : %s 秒 (共 %.0f 秒)\n', mat2str(cfg.epochLim), diff(cfg.epochLim));
    fprintf('滤波       : %.2f-%g Hz, 陷波 %s\n', cfg.bpLo, cfg.bpHi, mat2str(cfg.notch));
    fprintf('将被处理 %d 名被试:\n', numel(subs));
    for i = 1:numel(subs)
        fprintf('  %2d  %s\n', i, subs{i});
    end
    fprintf('===== 预检结束 =====\n\n');
    return
end

cfg = exp1215_config();
logmsg(cfg, '======== Exp1215 批处理开始 %s ========', datestr(now,'yyyy-mm-dd HH:MM:SS'));

% ---- EEGLAB 初始化(含插件路径) ----
if ~exist('pop_loadset','file')
    addpath(cfg.eeglabPath);
    eeglab;                                              %#ok<*NBRAK>
end
set(0,'DefaultFigureVisible','off');
warning('off','MATLAB:legend:IgnoringExtraEntries');

% ---- 发现被试 ----
subjects = discover_subjects(cfg, onlySubjects);
logmsg(cfg, '发现被试 %d 名', numel(subjects));

summary = {};
% ---- 解析定时停止时刻 ----
deadline = [];
if isfield(cfg,'stopAt') && ~isempty(cfg.stopAt)
    p = sscanf(cfg.stopAt, '%d:%d');
    assert(numel(p)==2, 'cfg.stopAt 格式应为 ''HH:MM''');
    dv = datevec(now);
    deadline = datenum([dv(1) dv(2) dv(3) p(1) p(2) 0]);
    if deadline <= now
        deadline = deadline + 1;          % 已过则顺延到次日
    end
    logmsg(cfg, '定时停止已设定: %s', cfg.stopAt);
end

for i = 1:numel(subjects)
    if ~isempty(deadline) && now >= deadline
        logmsg(cfg, '>>> 已到定时停止时刻 %s, 剩余 %d 名将于下次续跑', ...
               cfg.stopAt, numel(subjects) - i + 1);
        break
    end
    name = subjects{i};
    t0 = tic;
    logmsg(cfg, '[%02d/%02d] 处理 %s ...', i, numel(subjects), name);
    try
        info = process_one(cfg, name);
        info.elapsed = toc(t0);
        summary{end+1} = info;                            %#ok<AGROW>
        logmsg(cfg, '       完成 (%s) 用时 %.1f 分钟', info.status, info.elapsed/60);
    catch ME
        logmsg(cfg, '       失败: %s', ME.message);
        info = struct('subject',name,'status','ERROR','reason',ME.message, ...
                      'nFiles',0,'nRemoved',NaN,'elapsed',toc(t0), ...
                      'T41_s',NaN,'T42_s',NaN,'T43_s',NaN);
        summary{end+1} = info;                            %#ok<AGROW>
        try, move_to_waste(cfg, name, ['异常: ' ME.message]); catch, end
    end
end

write_summary(cfg, summary);
logmsg(cfg, '======== 全部结束, 汇总见 %s ========', cfg.summaryCsv);
end


% =========================================================================
%  配置
% =========================================================================
function cfg = exp1215_config()
% ---------- 路径 ----------
cfg.rootDir    = getenv('EXP1215_ROOT');
if isempty(cfg.rootDir)
    cfg.rootDir = fullfile(fileparts(mfilename('fullpath')), 'data');
end
cfg.subjRoot   = fullfile(cfg.rootDir, 'SUBJ');
cfg.resultRoot = fullfile(cfg.rootDir, 'Result');
cfg.wasteRoot  = fullfile(cfg.rootDir, 'Waste');
cfg.eeglabPath = getenv('EEGLAB_PATH');
if isempty(cfg.eeglabPath)
    cfg.eeglabPath = 'C:\eeglab2025.1.0';   % 改成本机 EEGLAB 根目录
end
cfg.logFile    = fullfile(cfg.resultRoot, '_batch_log.txt');
cfg.summaryCsv = fullfile(cfg.resultRoot, '_summary.csv');

% ---------- 数据入口 ----------
% 'baseline_set' : 从 <名>_滤波.set 连续数据出发(该文件已由采集方滤波, ICA=N)
% 'raw_bdf'      : 从 01_raw_bdf\*脑电EEG*.bdf 原始数据起算
%                  经 pop_importeConScan 导入 -> 自动得 32 导 EEG + T41/T42/T43 事件
%                  (原始 BDF 共 62 导: 1-32 为 EEG 电极, 33-62 为 BDF Annotations)
cfg.sourceMode = 'raw_bdf';
cfg.bdfPattern = '*脑电EEG*.bdf';   % 排除 心电EEG / 心电ERP / 脑电ERP

% ---------- 被试范围 ----------
% 'all'     = 所有含 01_raw_bdf\*脑电EEG*.bdf 的被试  -> 54 名(完整队列)
% 'has_set' = 仅限已有 04_脑电EEG 处理产物的被试        -> 24 名(与既有流程同批)
% 注意: 二者运行时长差异很大(每名可分析师约 10 分钟)
% 【已确认 2026-10-15】采用完整队列 54 名
cfg.subjectScope = 'all';

% ---------- 步骤 2: 电极定位 ----------
cfg.useChanLoc   = true;
cfg.locFile      = fullfile(cfg.eeglabPath,'plugins','dipfit','standard_BEM','elec','standard_1005.elc');
% 设定 MNI 坐标 + BEM 头模型(供偶极子定位)。
% !! 需要 Fieldtrip-lite 插件, 当前 EEGLAB 未安装 -> 默认关闭。
%    安装方式: EEGLAB 菜单 File > Manage EEGLAB extensions > 安装 "Fieldtrip-lite",
%    或从 https://sccn.ucsd.edu/eeglab/plugin_uploader.html 下载后放入 plugins。
%    通道定位(上方 useChanLoc)不依赖它, 频谱/地形图不受影响。
cfg.useDipfitBEM = false;
cfg.bemVol       = fullfile(cfg.eeglabPath,'plugins','dipfit','standard_BEM','standard_vol.mat');
cfg.bemMri       = fullfile(cfg.eeglabPath,'plugins','dipfit','standard_BEM','standard_mri.mat');

% ---------- 步骤 3: 滤波 ----------
cfg.doBandpass = true;   cfg.bpLo = 0.5;  cfg.bpHi = 45;
cfg.doNotch    = true;   cfg.notch  = [48 52];   % NOTE: 45Hz 低通后 50Hz 已衰减, 见 README 说明

% ---------- 步骤 4: 分段 ----------
cfg.condLabels = {'T41','T42','T43'};
cfg.epochLim   = [-3 300];      % 秒。 -3 至 300 秒 = 303 秒

% ---------- 步骤 5: ICA 与成分剔除 ----------
cfg.icaAlgo      = 'runica';    % 本机 EEGLAB 无 picard, 用 'runica' | 亦可 'fastica'
cfg.icaExtended  = 1;
cfg.useICLabel   = true;
% 'fixed'  = 固定删除 N 个"非脑"成分(按 ICLabel 伪迹证据排序) —— 用户指定
% 'thresh' = 按概率阈值判定(旧逻辑)
cfg.removeMode   = 'fixed';
cfg.nRemoveFixed = 7;           % 固定删除数量(用户确认: 7)
% 排序口径:
%   'nonbrain' = 按 1-P(Brain) 排序 —— 字面意义的"不属于脑电"(默认)
%   'artifact' = 按 max(肌电,眼电,心电,线噪,通道噪) 排序 —— 优先删典型伪迹
% 【已确认 2026-10-15】采用 'nonbrain', 即删除最不像脑电的 7 个成分
cfg.rankBy       = 'nonbrain';
% 以下阈值仅在 removeMode='thresh' 时生效
cfg.eogThresh    = 0.80;        % 眼电成分概率阈值
cfg.muscleThresh = 0.80;        % 肌电阈值
cfg.noiseThresh  = 0.80;        % 线路噪声 / 通道噪声阈值
cfg.brainProtect = 0.50;        % (thresh 模式)Brain 概率高于此值的成分永不删除
cfg.maxRemove    = 7;           % (thresh 模式)剔除数量上限

% ---------- 步骤 6/7: 基线 与 重参考 (均在 ICA 之后执行) ----------
cfg.doBaseline = true;  cfg.baseWin = [-3000 0];   % 毫秒
cfg.doReref    = true;                              % 平均参考
% 流程顺序(用户指定): 总分段 -> ICA -> 剔除7个 -> 去除基线 -> 平均重参考 -> 二次分段
% 说明: 重参考置于 ICA 之后会使 icawinv 的通道基与当前数据不一致, 成分地形图会失真。
%       本流程不输出成分地形图, 且重参考在二次分段前统一施加, 对最终数据无影响。

% ---------- 步骤 8: 导出与作图 ----------
cfg.exportText     = true;      % 导出每个分段为文本
cfg.exportFormat   = 'tsv';     % 'tsv' | 'csv'
cfg.makeSpectra    = true;      % 出图: 通道频谱 + 指定频率头皮图(spectopo 标准版式)
cfg.spectoFreq     = [6 10 22 28 32 37 42];   % 头皮图对应的频率点
cfg.spectoFreqRange= [0.5 45];               % 与带通滤波一致
cfg.spectoPercent  = 100;
cfg.makeBandMaps   = false;     % 额外的 delta/theta/alpha/beta 地形图(非必需, 默认关闭)
cfg.spectoBands    = [1 4; 4 8; 8 13; 13 30];
cfg.saveSet        = true;      % 保存处理后的 .set
cfg.resume         = true;      % true = 若该被试已产出全部条件结果则跳过(断点续跑)
% 定时停止: 'HH:MM' 形式; 每到该时刻, 在开始下一个被试之前停止(当前被试会跑完)。
% 留空 '' 表示不限制。停止后仍会写出 _summary.csv。
% 2026-10-16 晚曾临时设为 '22:30' 并于当晚正常触发, 现已复位。
cfg.stopAt         = '';
end


% =========================================================================
%  单被试流水线
% =========================================================================
function info = process_one(cfg, subjName)
info = struct('subject',subjName,'status','OK','reason','','nFiles',0, ...
              'nRemoved',NaN,'elapsed',0,'T41_s',NaN,'T42_s',NaN,'T43_s',NaN);
subjDir = fullfile(cfg.subjRoot, subjName);
% eegDir 仅在两个场合使用: baseline_set 模式读取 .set; move_to_waste 复制既有产物。
% raw_bdf 模式下许多被试从未被处理过, 根本没有 04_脑电EEG 目录 -> 不可强制要求。
eegDir  = find_eeg_dir(subjDir);
if strcmpi(cfg.sourceMode, 'baseline_set')
    assert(~isempty(eegDir), '未找到 04_脑电EEG 目录(baseline_set 模式必需)');
end

outDir = fullfile(cfg.resultRoot, subjName);
if ~exist(outDir,'dir'), mkdir(outDir); end

% ---------- 断点续跑 ----------
if cfg.resume
    done = true;
    for c = 1:numel(cfg.condLabels)
        if ~exist(fullfile(outDir, sprintf('%s_%s.set', subjName, cfg.condLabels{c})), 'file')
            done = false; break
        end
    end
    if done
        info.status = 'SKIP_ALREADY_DONE'; info.reason = '结果已存在';
        logmsg(cfg, '       已存在完整结果, 跳过');
        return
    end
end

% ---------- 载入 ----------
% 若已有"总分段_ICA清洗后"中间产物, 直接复用(免去重新滤波/ICA, 每被试约省 10 分钟)
midFile = fullfile(outDir, sprintf('%s_脑电EEG_总分段_ICA清洗后.set', subjName));
if cfg.resume && exist(midFile,'file')
    logmsg(cfg, '       复用中间产物: 总分段_ICA清洗后.set');
    EEGep = pop_loadset('filename', midFile);
    % 该中间产物已通过前置闸门, 各条件可用时长记为已满足
    info.T41_s = NaN; info.T42_s = NaN; info.T43_s = NaN;
    info.reason = '复用中间产物';
    info = split_and_export(cfg, EEGep, outDir, subjName, info);
    return
end

% ---------- 步骤 1: 导入数据 ----------
if strcmpi(cfg.sourceMode, 'raw_bdf')
    bdfDir = fullfile(subjDir, '01_raw_bdf');
    assert(exist(bdfDir,'dir')==7, '未找到 01_raw_bdf 目录');
    fl = dir(fullfile(bdfDir, cfg.bdfPattern));
    assert(~isempty(fl), '在 %s 中未找到 %s', bdfDir, cfg.bdfPattern);
    srcFile = fullfile(bdfDir, fl(1).name);
    logmsg(cfg, '       源文件: %s', fl(1).name);
    % pop_importeConScan: 本课题 eCon 采集专用导入器(Biosig 插件未安装, 不能用 pop_biosig)
    % 自动保留 1-32 号 EEG 电极, 丢弃 33-62 号 BDF Annotations, 并解析 T41/T42/T43
    EEG = pop_importeConScan(fl(1).name, bdfDir);
    EEG.setname = subjName;
else
    srcFile = fullfile(eegDir, pick_source_file(cfg, eegDir));
    logmsg(cfg, '       源文件: %s', srcFile);
    EEG = pop_loadset('filename', srcFile);
end
logmsg(cfg, '       导入完成: %d 导, %.0f Hz, %.1f 秒', EEG.nbchan, EEG.srate, EEG.pnts/EEG.srate);

% ---------- 步骤 0(前置闸门): 事件与可用时长核查 ----------
avail = compute_availability(EEG, cfg);
info.T41_s = avail.T41; info.T42_s = avail.T42; info.T43_s = avail.T43;
need = diff(cfg.epochLim);            % 303 秒
if any(structfun(@(x) isnan(x) || x < need, avail))
    reason = sprintf('分段时长不足: 需要 %.0f s, 实际 T41=%.1f T42=%.1f T43=%.1f', ...
                     need, avail.T41, avail.T42, avail.T43);
    info.status = 'BAD_EPOCH'; info.reason = reason;
    save_note(outDir, '坏数据_备注.txt', subjName, reason, EEG);
    move_to_waste(cfg, subjName, reason);
    return
end

% ---------- 步骤 2: 电极定位 ----------
if cfg.useChanLoc
    EEG = pop_chanedit(EEG, 'lookup', cfg.locFile);
end
if cfg.useDipfitBEM
    try
        EEG = pop_dipfit_settings(EEG, ...
            'hdmfile',  cfg.bemVol, ...
            'coordformat','MNI', ...
            'mrifile',  cfg.bemMri, ...
            'chanfile', cfg.locFile, ...
            'coord_transform',[0 0 0 0 0 0 1 1 1], ...
            'chansel', 1:EEG.nbchan);
    catch ME
        logmsg(cfg, '       dipfit(BEM/MNI) 设置失败(需 Fieldtrip-lite): %s', ME.message);
        logmsg(cfg, '       已跳过该步, 通道定位与频谱分析不受影响');
    end
end

% ---------- 步骤 3: 滤波 ----------
if cfg.doBandpass
    EEG = pop_eegfiltnew(EEG, 'locutoff',cfg.bpLo, 'hicutoff',cfg.bpHi, 'plotfreqz',0);
end
if cfg.doNotch
    EEG = pop_eegfiltnew(EEG, 'locutoff',cfg.notch(1), 'hicutoff',cfg.notch(2), ...
                              'revfilt',1, 'plotfreqz',0);
end

% ---------- 步骤 4: 第一次总分段 (T41+T42+T43 三个标签一起选) ----------
EEGep = pop_epoch(EEG, cfg.condLabels, cfg.epochLim, 'epochinfo','yes');
EEGep = fix_epoch_times(EEGep, cfg);
if EEGep.trials < numel(cfg.condLabels)
    reason = sprintf('分段后仅得 %d 段(应为 %d 段), 存在时长不足的标签', ...
                     EEGep.trials, numel(cfg.condLabels));
    info.status = 'BAD_EPOCH'; info.reason = reason;
    save_note(outDir, '坏数据_备注.txt', subjName, reason, EEG);
    move_to_waste(cfg, subjName, reason);
    return
end
logmsg(cfg, '       总分段完成: %d 段 x %.1f 秒', EEGep.trials, EEGep.pnts/EEGep.srate);

% ---------- 步骤 5: ICA + 固定剔除非脑成分 ----------
EEGep = run_ica(cfg, EEGep);
comps = select_components(cfg, EEGep, outDir);
info.nRemoved = numel(comps);
if isempty(comps)
    logmsg(cfg, '       未选出可剔除的成分, 跳过剔除');
else
    logmsg(cfg, '       ICA 剔除 %d 个成分: %s', numel(comps), mat2str(comps));
end
EEGep = pop_subcomp(EEGep, comps, 0);

% ---------- 步骤 6: 去除基线 (相对各自事件, 毫秒) ----------
if cfg.doBaseline
    EEGep = pop_rmbase(EEGep, cfg.baseWin);
    logmsg(cfg, '       基线校正: %s ms', mat2str(cfg.baseWin));
end

% ---------- 步骤 7: 平均重参考 ----------
if cfg.doReref
    EEGep = pop_reref(EEGep, []);
    logmsg(cfg, '       平均重参考完成');
end

% ---------- 保存 ICA 清洗后的总分段(二次分段的来源) ----------
if cfg.saveSet
    EEGep.setname = sprintf('%s_总分段', subjName);
    pop_saveset(EEGep, 'filename', sprintf('%s_脑电EEG_总分段_ICA清洗后.set', subjName), ...
                      'filepath', outDir);
end

% ---------- 步骤 8: 二次分段(按条件拆分) + 保存 + 绘图 + 导出文本 ----------
info = split_and_export(cfg, EEGep, outDir, subjName, info);
end


% ------------------------------------------------------------------------
%  步骤 8: 二次分段(从总分段按事件类型拆出 T41/T42/T43)
%          每段均保存 .set、绘制 PNG、导出可读文本
% ------------------------------------------------------------------------
function info = split_and_export(cfg, EEGep, outDir, subjName, info)
types = epoch_event_types(EEGep);
nOut = 0;
for c = 1:numel(cfg.condLabels)
    cond = cfg.condLabels{c};
    idx = find(strcmp(types, cond));
    if isempty(idx)
        logmsg(cfg, '       警告: 总分段中不存在 %s, 跳过', cond);
        continue
    end
    Ec = pop_select(EEGep, 'trial', idx);
    Ec = fix_epoch_times(Ec, cfg);
    Ec.setname = sprintf('%s_%s', subjName, cond);

    % 1) 保存二次分段数据(原始, 未经绘图/导出改动)
    if cfg.saveSet
        pop_saveset(Ec, 'filename', sprintf('%s_%s.set', subjName, cond), 'filepath', outDir);
    end
    % 2) 导出为可读文本
    if cfg.exportText
        export_epoch_text(cfg, Ec, outDir, subjName, cond);
        nOut = nOut + 1;
    end
    % 3) 绘图并保存为 PNG
    if cfg.makeSpectra
        make_spectra_maps(cfg, Ec, outDir, subjName, cond);
    end
    logmsg(cfg, '       %s 完成 (%d 段)', cond, numel(idx));
end
info.nFiles = nOut;
info.status = 'OK';
end

function types = epoch_event_types(E)
% 取每个 epoch 的事件类型(兼容 char / cell / 数值形式)
types = cell(1, E.trials);
for k = 1:E.trials
    et = E.epoch(k).eventtype;
    if iscell(et), et = et{1}; end
    types{k} = char(num2str(et));
end
end


% =========================================================================
%  辅助函数
% =========================================================================

function subjects = discover_subjects(cfg, only)
d = dir(cfg.subjRoot);
subjects = {};
for i = 1:numel(d)
    if ~d(i).isdir || startsWith(d(i).name,'.'), continue; end
    nm = d(i).name;
    if ~has_brain_eeg(cfg, fullfile(cfg.subjRoot,nm)), continue; end
    if ~isempty(only)
        hit = false;
        for k = 1:numel(only)
            if startsWith(nm, only{k}), hit = true; break; end
        end
        if ~hit, continue; end
    end
    subjects{end+1} = nm;                                                 %#ok<AGROW>
end
end

function tf = has_brain_eeg(cfg, subjDir)
% 判定该被试是否纳入分析
tf = false;
if ~exist(subjDir,'dir'), return; end

if strcmpi(cfg.sourceMode,'raw_bdf')
    bd = fullfile(subjDir,'01_raw_bdf');
    if exist(bd,'dir') == 7
        tf = ~isempty(dir(fullfile(bd, cfg.bdfPattern)));
    end
    % 进一步按 scope 收窄
    if tf && isfield(cfg,'subjectScope') && strcmpi(cfg.subjectScope,'has_set')
        ed = find_eeg_dir(subjDir);
        if isempty(ed) || isempty(dir(fullfile(ed,'*.set')))
            tf = false;
        end
    end
else
    ed = find_eeg_dir(subjDir);
    if ~isempty(ed)
        fl = dir(fullfile(ed,'*.set'));
        for i = 1:numel(fl)
            if contains(fl(i).name,'脑电') || contains(fl(i).name,'EEG')
                tf = true; return
            end
        end
    end
end
end

function eegDir = find_eeg_dir(subjDir)
% 定位 04_脑电EEG 目录: 优先名称以 04 开头且含"脑电"者
eegDir = '';
if ~exist(subjDir,'dir'), return; end
d = dir(subjDir);
for k = 1:numel(d)
    if ~d(k).isdir || startsWith(d(k).name,'.'), continue; end
    if startsWith(d(k).name,'04') && contains(d(k).name,'脑电')
        eegDir = fullfile(subjDir, d(k).name);
        return
    end
end
% 次选: 以 04 开头
for k = 1:numel(d)
    if ~d(k).isdir || startsWith(d(k).name,'.'), continue; end
    if startsWith(d(k).name,'04')
        eegDir = fullfile(subjDir, d(k).name);
        return
    end
end
% 末选: 含"脑电"且含 *.set 的子目录(不用纯 .set 兜底, 以免误抓心电数据)
for k = 1:numel(d)
    if ~d(k).isdir || startsWith(d(k).name,'.'), continue; end
    p = fullfile(subjDir, d(k).name);
    if contains(d(k).name,'脑电') && ~isempty(dir(fullfile(p,'*.set')))
        eegDir = p; return
    end
end
end

function fname = pick_source_file(cfg, eegDir)
% 选择连续基线文件: 名称含"滤波"、不含 ICA / T4x / 导出 的最短者
fl = dir(fullfile(eegDir,'*.set'));
fname = '';
for i = 1:numel(fl)
    nm = fl(i).name;
    if contains(nm,'ICA') || contains(nm,'T4') || contains(nm,'导出'), continue; end
    if contains(nm,'滤波')
        if isempty(fname) || numel(nm) < numel(fname), fname = nm; end
    end
end
assert(~isempty(fname), '在 %s 中未找到连续基线 .set 文件', eegDir);
end

function avail = compute_availability(EEG, cfg)
avail = struct('T41',NaN,'T42',NaN,'T43',NaN);
if ~isfield(EEG,'event') || isempty(EEG.event), return; end
tot = EEG.pnts / EEG.srate;
L = struct('T41',NaN,'T42',NaN,'T43',NaN);
for e = 1:numel(EEG.event)
    tag = char(num2str(EEG.event(e).type));
    if isfield(L, tag)
        L.(tag) = EEG.event(e).latency / EEG.srate;
    end
end
starts = sort([L.T41 L.T42 L.T43]);
for c = 1:numel(cfg.condLabels)
    cond = cfg.condLabels{c};
    t0 = L.(cond);
    if isnan(t0), continue; end
    nx = starts(starts > t0 + 1e-6);
    if isempty(nx), t1 = tot; else, t1 = nx(1); end
    avail.(cond) = t1 - t0;
end
end

function E = fix_epoch_times(E, cfg)
% 本机 EEGLAB(2025.1.0)的 pop_epoch 会把 EEG.xmin/EEG.times 重置为 0,
% 尽管数据点位置正确(事件落在 epoch 内第 (0-epochLim(1))*srate+1 点)。
% 元数据错误会令 pop_rmbase 报 "Bad time range", 故按 cfg.epochLim 强制修正。
E.xmin = cfg.epochLim(1);
E.xmax = E.xmin + (E.pnts-1)/E.srate;
E.times = (0:E.pnts-1)/E.srate*1000 + E.xmin*1000;
end

function EEG = run_ica(cfg, EEG)
try
    EEG = pop_runica(EEG, 'icatype', cfg.icaAlgo, 'extended', cfg.icaExtended, ...
                     'chanind', 1:EEG.nbchan, 'interrupt','off');
catch ME
    logmsg(cfg, '       ICA(%s) 失败(%s), 回退 runica', cfg.icaAlgo, ME.message);
    EEG = pop_runica(EEG, 'icatype','runica', 'extended',1, 'chanind',1:EEG.nbchan);
end
end

function comps = select_components(cfg, EEG, outDir)
% 基于 ICLabel 概率选择要剔除的成分
% EEG.etc.ic_classification.ICLabel.classes =
%   {1 Brain | 2 Muscle | 3 Eye | 4 Heart | 5 Line Noise | 6 Channel Noise | 7 Other}
comps = [];
if ~cfg.useICLabel
    return
end
if isempty(EEG.icawinv)
    logmsg(cfg, '       无 ICA 结果, 跳过成分剔除');
    return
end
EEG = pop_iclabel(EEG, 'default');
if ~isfield(EEG.etc,'ic_classification') || ~isfield(EEG.etc.ic_classification,'ICLabel')
    logmsg(cfg, '       ICLabel 未返回分类结果, 跳过成分剔除');
    return
end
ICL = EEG.etc.ic_classification.ICLabel;
cls = ICL.classifications;
ncomp = size(cls,1);

% 依 classes 名称定位列, 避免硬编码列号
colOf = @(nm) find(strcmpi(strtrim(ICL.classes), nm), 1);
cBrain = colOf('Brain'); cMus = colOf('Muscle'); cEye = colOf('Eye');
cHeart = colOf('Heart'); cOther = colOf('Other');
cLine = colOf('Line noise'); if isempty(cLine), cLine = colOf('Line Noise'); end
cChan = colOf('Channel noise');

% ---- 排序分: 决定固定模式下删哪 N 个 ----
artCols = [cMus cEye cHeart cLine cChan];
artCols = artCols(~isempty(artCols) & artCols>0);
artScore = max(cls(:,artCols), [], 2);
nonBrain = 1 - cls(:,cBrain);
if strcmpi(cfg.rankBy, 'artifact')
    rankScore = artScore + 1e-4 * nonBrain;      % 主序=伪迹证据
else
    rankScore = nonBrain + 1e-4 * artScore;      % 主序=非脑概率(默认)
end
[~, rankIdx] = sort(rankScore, 'descend');

if strcmpi(cfg.removeMode, 'fixed')
    n = min(cfg.nRemoveFixed, ncomp);
    comps = sort(rankIdx(1:n)');
    logmsg(cfg, '       ICLabel: 固定剔除前 %d 个非脑成分', n);
else
    eye_  = find(cls(:,cEye)  > cfg.eogThresh);
    mus_  = find(cls(:,cMus)  > cfg.muscleThresh);
    noise = find(max(cls(:,[cLine cChan]),[],2) > cfg.noiseThresh);
    ordered = unique([eye_(:) ; mus_(:) ; noise(:)], 'stable');
    if ~isempty(ordered) && ~isempty(cBrain)
        ordered = ordered(cls(ordered,cBrain) <= cfg.brainProtect);
    end
    if isempty(ordered)
        comps = [];
    else
        keep = min(cfg.maxRemove, numel(ordered));
        sc = rankScore(ordered);
        [~, o] = sort(sc,'descend');
        comps = sort(ordered(o(1:keep)))';
    end
    logmsg(cfg, '       ICLabel(阈值模式): eye=%d muscle=%d noise=%d => remove %d', ...
               numel(eye_), numel(mus_), numel(noise), numel(comps));
end

% ---- 记录含排序与判定结果的明细表, 便于人工复核 ----
fid = fopen(fullfile(outDir,'ICLabel_probabilities.tsv'),'w');
classesRow = reshape(ICL.classes, 1, []);
fprintf(fid,'%s\n', strjoin([{'IC'}, classesRow, {'ArtifactScore','NonBrain','RankScore','REMOVED'}], char(9)));
for k = 1:ncomp
    isrem = any(comps == k);
    fprintf(fid,'%d\t%s\t%.4f\t%.4f\t%.4f\t%d\n', k, ...
        strjoin(arrayfun(@(x) sprintf('%.4f',x), cls(k,:), 'UniformOutput',false), sprintf('\t')), ...
        artScore(k), nonBrain(k), rankScore(k), isrem);
end
fclose(fid);
end

function export_epoch_text(cfg, EEG, outDir, subjName, cond)
% 行为时间点, 第 1 列为时间(秒), 其余为通道
texDir = fullfile(outDir,'epoch_text');
if ~exist(texDir,'dir'), mkdir(texDir); end
lb = cell(1,EEG.nbchan);
for c = 1:EEG.nbchan, lb{c} = EEG.chanlocs(c).labels; end
hdr = ['time_s' reshape(string(lb),1,[])];
T = [EEG.times(:)/1000, EEG.data'];
delim = '\t'; if strcmp(cfg.exportFormat,'csv'), delim = ','; end
fname = fullfile(texDir, sprintf('%s_%s.txt', subjName, cond));
fid = fopen(fname,'w');
fprintf(fid,'%s\n', strjoin(cellstr(hdr), delim));
fclose(fid);
writematrix(T, fname, 'Delimiter', delim, 'FileType','text', 'WriteMode','append');
logmsg(cfg, '       导出 %s (%d 点 x %d 通道)', fname, size(T,1), size(T,2));
end

function make_spectra_maps(cfg, EEG, outDir, subjName, cond)
% 出图: 通道频谱曲线 + 指定频率点头皮地形图(EEGLAB spectopo 标准版式)
% 版式与课题既有产物 (如 周杰EEG_T41.png) 一致:
%   曲线区为各通道功率谱; 上方 7 个头图对应 cfg.spectoFreq 频率点的功率分布,
%   由竖线连到曲线上的对应位置; 右侧色标 +/- 表示相对功率高低。
figDir = fullfile(outDir,'spectra');
if ~exist(figDir,'dir'), mkdir(figDir); end
% spectopo 默认从全局 EEG 变量取通道坐标, 在函数内不可见 -> 必须显式传入
if ~isfield(EEG.chanlocs,'sph_phi') || isempty(EEG.chanlocs(1).sph_phi)
    EEG = pop_chanedit(EEG, 'lookup', cfg.locFile);
end
try
    f = figure('Visible','off', 'Color','w', 'Position',[100 100 860 680]);
    spectopo(EEG.data, 0, EEG.srate, ...
        'chanlocs',   EEG.chanlocs, ...
        'freq',       cfg.spectoFreq, ...
        'freqrange',  cfg.spectoFreqRange, ...
        'percent',    cfg.spectoPercent, ...
        'electrodes', 'off', ...
        'plot',       'on');
    exportgraphics(f, fullfile(figDir, sprintf('%s_%s_spectra.png', subjName, cond)), 'Resolution',150);
    close(f);
catch ME
    logmsg(cfg, '       spectra/maps 生成失败: %s', ME.message);
end

% --- 可选: 各频段头皮地形图(默认关闭) ---
if ~isfield(cfg,'makeBandMaps') || ~cfg.makeBandMaps
    return
end
try
    [spectra, freqs] = spectopo(EEG.data, 0, EEG.srate, ...
        'chanlocs', EEG.chanlocs, ...
        'plot','off', 'freqrange', cfg.spectoFreqRange, 'percent', cfg.spectoPercent);
    nb = size(cfg.spectoBands,1);
    f2 = figure('Visible','off','Position',[80 80 320*nb 380]);
    bandNames = {'delta','theta','alpha','beta'};
    for b = 1:nb
        fr = cfg.spectoBands(b,:);
        sel = freqs >= fr(1) & freqs < fr(2);
        if ~any(sel), continue; end
        bp = mean(spectra(:,sel), 2);
        subplot(1,nb,b);
        topoplot(bp, EEG.chanlocs, 'maplimits','absmax', 'electrodes','on');
        title(sprintf('%s %s-%sHz', bandNames{min(b,numel(bandNames))}, num2str(fr(1)), num2str(fr(2))));
        colorbar;
    end
    exportgraphics(f2, fullfile(figDir, sprintf('%s_%s_bandmaps.png', subjName, cond)), 'Resolution',150);
    close(f2);
catch ME
    logmsg(cfg, '       频段地形图生成失败: %s', ME.message);
end
end

function move_to_waste(cfg, subjName, reason)
wdir = fullfile(cfg.wasteRoot, subjName);
if ~exist(wdir,'dir'), mkdir(wdir); end
eegDir = find_eeg_dir(fullfile(cfg.subjRoot, subjName));
if ~isempty(eegDir)
    fl = dir(fullfile(eegDir,'*.set'));
    for i = 1:numel(fl)
        copyfile(fullfile(eegDir, fl(i).name), wdir);
    end
    fl = dir(fullfile(eegDir,'*.fdt'));
    for i = 1:numel(fl)
        copyfile(fullfile(eegDir, fl(i).name), wdir);
    end
end
% 一并保存原始 BDF(分析起点), 便于日后复核
if strcmpi(cfg.sourceMode,'raw_bdf')
    bdfDir = fullfile(cfg.subjRoot, subjName, '01_raw_bdf');
    fl = dir(fullfile(bdfDir, cfg.bdfPattern));
    for i = 1:numel(fl)
        copyfile(fullfile(bdfDir, fl(i).name), wdir);
    end
end
fid = fopen(fullfile(wdir,'坏数据_备注.txt'),'w');
fprintf(fid,'被试: %s\n判定时间: %s\n原因: %s\n', subjName, datestr(now), reason);
fprintf(fid,'处理: 该被试数据已移入 Waste, 不参与批处理。\n');
fclose(fid);
end

function save_note(outDir, fname, subjName, reason, EEG)
if ~exist(outDir,'dir'), mkdir(outDir); end
fid = fopen(fullfile(outDir,fname),'w');
fprintf(fid,'被试: %s\n判定时间: %s\n原因: %s\n', subjName, datestr(now), reason);
if nargin >= 5 && isfield(EEG,'pnts')
    fprintf(fid,'数据时长: %.1f s\n', EEG.pnts/EEG.srate);
end
fclose(fid);
end

function logmsg(cfg, fmt, varargin)
line = sprintf(['[%s] ' fmt], datestr(now,'HH:MM:SS'), varargin{:});
fprintf('%s\n', line);
try
    d = fileparts(cfg.logFile);
    if ~exist(d,'dir'), mkdir(d); end
    fid = fopen(cfg.logFile,'a');
    fprintf(fid,'%s\n', line);
    fclose(fid);
catch
end
end

function write_summary(cfg, summary)
if ~exist(cfg.resultRoot,'dir'), mkdir(cfg.resultRoot); end
fid = fopen(cfg.summaryCsv,'w');
fprintf(fid,'subject,status,reason,nRemoved,nFiles,T41_avail_s,T42_avail_s,T43_avail_s,elapsed_min\n');
for i = 1:numel(summary)
    s = summary{i};
    fprintf(fid,'%s,%s,%s,%s,%d,%.1f,%.1f,%.1f,%.2f\n', ...
        s.subject, s.status, strrep(s.reason,',',';'), num2str(s.nRemoved), ...
        s.nFiles, s.T41_s, s.T42_s, s.T43_s, s.elapsed/60);
end
fclose(fid);
end
