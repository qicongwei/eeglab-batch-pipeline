% =========================================================================
%  Exp1215 短段方案批量处理
%  用途: 处理上一轮被判"分段时长不足"的被试
%  与主脚本的差异: 逐条件单独分段 + 每段单独做 ICA
%  数据源: SUBJ\<被试>\01_raw_bdf\*脑电EEG*.bdf
%  输出:   Result\<被试>\  (结构与主流程一致)
%
%  根目录取环境变量 EXP1215_ROOT（与主脚本一致），被试目录名只含编号。
%
%  用法:
%    exp1215_short_batch                       % 处理默认名单
%    exp1215_short_batch({'S05'})              % 只处理指定被试(前缀匹配)
% =========================================================================
function exp1215_short_batch(onlySubjects)
if nargin < 1, onlySubjects = {}; end

cfg = short_config();

% ---- EEGLAB 初始化 ----
if ~exist('pop_loadset','file')
    addpath(cfg.eeglabPath);
    eeglab;
end
set(0,'DefaultFigureVisible','off');
warning('off','MATLAB:legend:IgnoringExtraEntries');

logmsg(cfg, '======== 短段方案批处理开始 %s ========', datestr(now,'yyyy-mm-dd HH:MM:SS'));

% ---- 确定被试名单 ----
subs = cfg.subjects;
if ~isempty(onlySubjects)
    keep = false(1,numel(subs));
    for k = 1:numel(onlySubjects)
        keep = keep | startsWith(subs, onlySubjects{k});
    end
    subs = subs(keep);
end
logmsg(cfg, '待处理 %d 名: %s', numel(subs), strjoin(subs, ', '));

summary = {};
for i = 1:numel(subs)
    nm = subs{i};
    t0 = tic;
    logmsg(cfg, '[%02d/%02d] 处理 %s ...', i, numel(subs), nm);
    try
        info = do_subject(cfg, nm);
        info.elapsed = toc(t0);
        summary{end+1} = info;                                    %#ok<AGROW>
        logmsg(cfg, '       完成 (%s) 用时 %.1f 分钟', info.status, info.elapsed/60);
    catch ME
        logmsg(cfg, '       失败: %s', ME.message);
        summary{end+1} = struct('subject',nm,'status','ERROR','reason',ME.message, ...
                                'nCond',0,'conds','','elapsed',toc(t0));  %#ok<AGROW>
    end
end

write_summary(cfg, summary);
logmsg(cfg, '======== 全部结束, 汇总见 %s ========', cfg.summaryCsv);
end


% =========================================================================
function cfg = short_config()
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
cfg.logFile    = fullfile(cfg.resultRoot, '_short_log.txt');
cfg.summaryCsv = fullfile(cfg.resultRoot, '_short_summary.csv');

% 默认名单(上一轮判为"时长不足/缺标签但部分可用"的被试)
cfg.subjects = {'S05','S07','S28','S38'};   % 换成你自己的被试编号

cfg.bdfPattern = '*脑电EEG*.bdf';

% 电极定位
cfg.locFile = fullfile(cfg.eeglabPath,'plugins','dipfit','standard_BEM','elec','standard_1005.elc');

% 滤波
cfg.doBandpass = true;  cfg.bpLo = 0.5;  cfg.bpHi = 45;
cfg.doNotch    = true;  cfg.notch = [48 52];

% 分段: 一律从 -3 秒开始; 上限 300 秒; 不足则用实际可用时长
cfg.condLabels = {'T41','T42','T43'};
cfg.epochPre   = -3;
cfg.epochMax   = 300;
cfg.minAvailSec = 60;      % 可用时长低于此值的条件直接放弃, 不出图不出数据

% ICA 与成分剔除
cfg.icaAlgo      = 'runica';
cfg.icaExtended  = 1;
cfg.nRemoveFixed = 7;
cfg.rankBy       = 'nonbrain';   % 按 1-P(Brain) 降序

% 基线 / 重参考
cfg.doBaseline = true;  cfg.baseWin = [-3000 0];   % 毫秒
cfg.doReref    = true;

% 输出
cfg.exportText      = true;
cfg.makeSpectra     = true;
cfg.spectoFreq      = [6 10 22 28 32 37 42];
cfg.spectoFreqRange = [0.5 45];
cfg.spectoPercent   = 100;
cfg.saveSet         = true;
cfg.resume          = true;
end


% =========================================================================
function info = do_subject(cfg, subjName)
info = struct('subject',subjName,'status','OK','reason','', ...
              'nCond',0,'conds','','elapsed',0);

subjDir = fullfile(cfg.subjRoot, subjName);
bdfDir  = fullfile(subjDir, '01_raw_bdf');
assert(exist(bdfDir,'dir')==7, 'missing 01_raw_bdf');
fl = dir(fullfile(bdfDir, cfg.bdfPattern));
assert(~isempty(fl), 'no BDF');

outDir = fullfile(cfg.resultRoot, subjName);
if ~exist(outDir,'dir'), mkdir(outDir); end

% ---- 断点续跑: 若已有任一条件结果则跳过 ----
if cfg.resume && ~isempty(dir(fullfile(outDir,'*_T4*.set')))
    logmsg(cfg, '       already done, skip');
    info.status = 'SKIP_ALREADY_DONE';
    return
end

% ---- 导入 ----
logmsg(cfg, '       source: %s', fl(1).name);
EEG = pop_importeConScan(fl(1).name, bdfDir);
EEG.setname = subjName;
logmsg(cfg, '       imported: %d ch, %.0f Hz, %.1f s', EEG.nbchan, EEG.srate, EEG.pnts/EEG.srate);

% ---- 标签数校验(防御: EEG 应恰为 3 个标签) ----
nTag = count_cond_events(EEG, cfg.condLabels);
if nTag > numel(cfg.condLabels)
    logmsg(cfg, '       WARNING: 检测到 %d 个条件事件(应为 3), 可能误读了 ERP 文件', nTag);
end

% ---- 电极定位 + 滤波 ----
EEG = pop_chanedit(EEG, 'lookup', cfg.locFile);
if cfg.doBandpass
    EEG = pop_eegfiltnew(EEG, 'locutoff',cfg.bpLo, 'hicutoff',cfg.bpHi, 'plotfreqz',0);
end
if cfg.doNotch
    EEG = pop_eegfiltnew(EEG, 'locutoff',cfg.notch(1), 'hicutoff',cfg.notch(2), ...
                              'revfilt',1, 'plotfreqz',0);
end

% ---- 逐条件可用时长 ----
av = compute_avail(EEG, cfg);

% ---- 逐条件单独分段 + 单独 ICA ----
doneConds = {};
for c = 1:numel(cfg.condLabels)
    cond = cfg.condLabels{c};
    A = av.(cond);

    if isnan(A)
        logmsg(cfg, '       %s: 无事件标记, 跳过', cond);
        continue
    end
    if A < cfg.minAvailSec
        logmsg(cfg, '       %s: 可用 %.1f s < 门槛 %.0f s, 跳过', cond, A, cfg.minAvailSec);
        continue
    end

    winHi = min(A, cfg.epochMax);
    logmsg(cfg, '       %s: avail=%.1f s -> window [%.1f %.1f] = %.1f s', ...
           cond, A, cfg.epochPre, winHi, winHi - cfg.epochPre);

    Ec = pop_epoch(EEG, {cond}, [cfg.epochPre winHi], 'epochinfo','no');
    if isempty(Ec.data) || Ec.trials < 1
        logmsg(cfg, '       %s: 分段失败, 跳过', cond);
        continue
    end
    Ec = fix_epoch_times(Ec, cfg.epochPre);

    % --- 该段单独 ICA ---
    Ec = run_ica(cfg, Ec);
    comps = select_components(cfg, Ec, outDir, cond);
    logmsg(cfg, '       %s: remove %d comps %s', cond, numel(comps), mat2str(comps));
    if ~isempty(comps)
        Ec = pop_subcomp(Ec, comps, 0);
    end

    % --- 基线 + 重参考 ---
    if cfg.doBaseline, Ec = pop_rmbase(Ec, cfg.baseWin); end
    if cfg.doReref,    Ec = pop_reref(Ec, []); end

    Ec.setname = sprintf('%s_%s', subjName, cond);

    if cfg.saveSet
        pop_saveset(Ec, 'filename', sprintf('%s_%s.set', subjName, cond), 'filepath', outDir);
    end
    if cfg.exportText
        export_epoch_text(cfg, Ec, outDir, subjName, cond);
    end
    if cfg.makeSpectra
        make_spectra_maps(cfg, Ec, outDir, subjName, cond);
    end

    doneConds{end+1} = sprintf('%s(%.0fs)', cond, Ec.pnts/Ec.srate);  %#ok<AGROW>
end

if isempty(doneConds)
    info.status = 'NO_COND';
    info.reason = '无任何条件满足时长门槛';
    save_note(cfg, outDir, subjName, av, info.reason);
    return
end

info.nCond = numel(doneConds);
info.conds = strjoin(doneConds, ' ');
info.status = 'OK';
save_note(cfg, outDir, subjName, av, '');

% ---- 成功后标注 Waste 记录 ----
mark_waste_resolved(cfg, subjName);
end


% =========================================================================
%  辅助函数
% =========================================================================
function av = compute_avail(EEG, cfg)
% 每个条件的可用时长 = 该事件到"下一个任意条件事件(或记录末尾)"的间隔
av = struct();
for c = 1:numel(cfg.condLabels), av.(cfg.condLabels{c}) = NaN; end
if ~isfield(EEG,'event') || isempty(EEG.event), return; end

lat = struct();
for c = 1:numel(cfg.condLabels), lat.(cfg.condLabels{c}) = NaN; end
allLat = [];
for e = 1:numel(EEG.event)
    tag = char(num2str(EEG.event(e).type));
    t = EEG.event(e).latency / EEG.srate;
    if isfield(lat, tag), lat.(tag) = t; end
    allLat(end+1) = t;                                        %#ok<AGROW>
end
allLat = sort(allLat);
tot = EEG.pnts / EEG.srate;
for c = 1:numel(cfg.condLabels)
    cond = cfg.condLabels{c};
    t0 = lat.(cond);
    if isnan(t0), continue; end
    nx = allLat(allLat > t0 + 1e-6);
    if isempty(nx), t1 = tot; else, t1 = nx(1); end
    av.(cond) = t1 - t0;
end
end


function n = count_cond_events(EEG, conds)
n = 0;
if ~isfield(EEG,'event'), return; end
for e = 1:numel(EEG.event)
    tag = char(num2str(EEG.event(e).type));
    if any(strcmp(conds, tag)), n = n + 1; end
end
end


function E = fix_epoch_times(E, pre)
% 本机 EEGLAB 的 pop_epoch 会把 xmin/times 重置为 0, 需按窗口左边界强制修正
E.xmin = pre;
E.xmax = E.xmin + (E.pnts-1)/E.srate;
E.times = (0:E.pnts-1)/E.srate*1000 + E.xmin*1000;
end


function EEG = run_ica(cfg, EEG)
try
    EEG = pop_runica(EEG, 'icatype', cfg.icaAlgo, 'extended', cfg.icaExtended, ...
                     'chanind', 1:EEG.nbchan, 'interrupt','off');
catch ME
    logmsg(cfg, '       ICA failed (%s), fallback', ME.message);
    EEG = pop_runica(EEG, 'icatype','runica', 'extended',1, 'chanind',1:EEG.nbchan);
end
end


function comps = select_components(cfg, EEG, outDir, cond)
% 固定删除 N 个"最不像脑"的成分: 按 1-P(Brain) 降序
comps = [];
if isempty(EEG.icawinv), return; end
EEG = pop_iclabel(EEG, 'default');
if ~isfield(EEG.etc,'ic_classification') || ~isfield(EEG.etc.ic_classification,'ICLabel')
    return
end
ICL = EEG.etc.ic_classification.ICLabel;
cls = ICL.classifications;
ncomp = size(cls,1);

colOf = @(nm) find(strcmpi(strtrim(ICL.classes), nm), 1);
cBrain = colOf('Brain'); cMus = colOf('Muscle'); cEye = colOf('Eye');
cHeart = colOf('Heart'); cLine = colOf('Line noise');
if isempty(cLine), cLine = colOf('Line Noise'); end
cChan = colOf('Channel noise');

artCols = [cMus cEye cHeart cLine cChan];
artCols = artCols(~isempty(artCols) & artCols>0);
artScore = max(cls(:,artCols), [], 2);
nonBrain = 1 - cls(:,cBrain);
rankScore = nonBrain + 1e-4 * artScore;

[~, rankIdx] = sort(rankScore, 'descend');
n = min(cfg.nRemoveFixed, ncomp);
comps = sort(rankIdx(1:n)');

fid = fopen(fullfile(outDir, sprintf('ICLabel_%s.tsv', cond)), 'w');
fprintf(fid,'%s\n', strjoin([{'IC'}, reshape(ICL.classes,1,[]), ...
        {'ArtifactScore','NonBrain','RankScore','REMOVED'}], char(9)));
for k = 1:ncomp
    isrem = any(comps == k);
    fprintf(fid,'%d\t%s\t%.4f\t%.4f\t%.4f\t%d\n', k, ...
        strjoin(arrayfun(@(x) sprintf('%.4f',x), cls(k,:), 'UniformOutput',false), sprintf('\t')), ...
        artScore(k), nonBrain(k), rankScore(k), isrem);
end
fclose(fid);
end


function export_epoch_text(cfg, EEG, outDir, subjName, cond)
texDir = fullfile(outDir,'epoch_text');
if ~exist(texDir,'dir'), mkdir(texDir); end
lb = cell(1,EEG.nbchan);
for c = 1:EEG.nbchan, lb{c} = EEG.chanlocs(c).labels; end
hdr = ['time_s' reshape(string(lb),1,[])];
T = [EEG.times(:)/1000, EEG.data'];
fname = fullfile(texDir, sprintf('%s_%s.txt', subjName, cond));
fid = fopen(fname,'w');
fprintf(fid,'%s\n', strjoin(cellstr(hdr), '\t'));
fclose(fid);
writematrix(T, fname, 'Delimiter','\t', 'FileType','text', 'WriteMode','append');
logmsg(cfg, '       export %s (%d x %d)', cond, size(T,1), size(T,2));
end


function make_spectra_maps(cfg, EEG, outDir, subjName, cond)
figDir = fullfile(outDir,'spectra');
if ~exist(figDir,'dir'), mkdir(figDir); end
if ~isfield(EEG.chanlocs,'sph_phi') || isempty(EEG.chanlocs(1).sph_phi)
    EEG = pop_chanedit(EEG, 'lookup', cfg.locFile);
end
try
    f = figure('Visible','off','Color','w','Position',[100 100 860 680]);
    spectopo(EEG.data, 0, EEG.srate, ...
        'chanlocs', EEG.chanlocs, 'freq', cfg.spectoFreq, ...
        'freqrange', cfg.spectoFreqRange, 'percent', cfg.spectoPercent, ...
        'electrodes','off', 'plot','on');
    exportgraphics(f, fullfile(figDir, sprintf('%s_%s_spectra.png', subjName, cond)), 'Resolution',150);
    close(f);
catch ME
    logmsg(cfg, '       spectra failed: %s', ME.message);
end
end


function save_note(cfg, outDir, subjName, av, extra)
fid = fopen(fullfile(outDir,'处理说明_短段方案.txt'), 'w');
fprintf(fid, 'subject: %s\n', subjName);
fprintf(fid, 'time: %s\n', datestr(now));
fprintf(fid, 'pipeline: per-condition epoching + per-segment ICA\n');
fprintf(fid, 'epoch window: [%.1f  min(avail,%d)] s\n', cfg.epochPre, cfg.epochMax);
fprintf(fid, 'min avail threshold: %d s\n', cfg.minAvailSec);
fprintf(fid, 'ICA: runica, fixed removal of %d least-brain comps\n', cfg.nRemoveFixed);
fprintf(fid, '\n--- availability (s) ---\n');
cs = fieldnames(av);
for c = 1:numel(cs)
    fprintf(fid, '  %s : %.1f\n', cs{c}, av.(cs{c}));
end
if ~isempty(extra), fprintf(fid, '\nnote: %s\n', extra); end
fclose(fid);
end


function mark_waste_resolved(cfg, subjName)
p = fullfile(cfg.wasteRoot, subjName, '坏数据_备注.txt');
if ~exist(p,'file'), return; end
old = fileread(p);
fid = fopen(p,'w');
fprintf(fid, '[RESOLVED %s] 已用短段方案分析成功, 结果见 Result\\%s\\\n\n--- 原始记录 ---\n%s', ...
        datestr(now,'yyyy-mm-dd HH:MM'), subjName, old);
fclose(fid);
end


function write_summary(cfg, summary)
fid = fopen(cfg.summaryCsv, 'w');
fprintf(fid, 'subject,status,reason,nCond,conds,elapsed_min\n');
for i = 1:numel(summary)
    s = summary{i};
    fprintf(fid, '%s,%s,%s,%d,%s,%.2f\n', s.subject, s.status, ...
            strrep(s.reason, ',', ';'), s.nCond, strrep(s.conds, ',', ';'), s.elapsed/60);
end
fclose(fid);
end


function logmsg(cfg, fmt, varargin)
line = sprintf(['[%s] ' fmt], datestr(now,'HH:MM:SS'), varargin{:});
fprintf('%s\n', line);
try
    d = fileparts(cfg.logFile);
    if ~exist(d,'dir'), mkdir(d); end
    fid = fopen(cfg.logFile, 'a');
    fprintf(fid, '%s\n', line);
    fclose(fid);
catch
end
end
