% RaPlace place-recognition evaluation in GNU Octave.
% Runs the upstream MATLAB/pr_src functions (generateRadon, fast_dft, dist_btn_pose)
% with the query/candidate loop of MATLAB/main.m, fixing what prevents main.m from running:
%   - `criteriaaa(crit)` (undefined) in the progress message      -> removed
%   - `revisitness` (undefined) used to split TN/FN                -> defined as in Scan
%     Context: a true revisit exists if any candidate (older than num_node_enough_apart
%     frames) lies within revisit_criteria of the query
%   - hard-coded '/somewhere/...' data and save paths              -> SEQ_DIR / OUT_DIR env
%   - top-N loop: all 25 rows are identical (only the top-1 match is computed), kept as 1
% Environment: SEQ_DIR (sequence dir with global_pose.csv and sensor_data/radar/backward_cart),
%              OUT_DIR, REVISIT_CRITERIA (e.g. "5 10 20"), RAPLACE_SRC (repo root)
pkg load image
src = getenv('RAPLACE_SRC'); if isempty(src), src = '/raplace'; end
addpath(fullfile(src, 'MATLAB', 'pr_src'));
data_path = getenv('SEQ_DIR'); if data_path(end) ~= '/', data_path = [data_path '/']; end
out_dir = getenv('OUT_DIR'); if isempty(out_dir), out_dir = tempdir; end
crit_str = getenv('REVISIT_CRITERIA'); if isempty(crit_str), crit_str = '5 10 20'; end
criteria = str2num(crit_str);

printf('[octave] processing %s\n', data_path);
down_shape = 0.1;
t0 = tic;
[data_sinofft, data_rowkeys, data_poses] = generateRadon(data_path, down_shape);
t_radon = toc(t0);
num_queries = size(data_poses, 1);
printf('[octave] %d scans -> sinogram FFT descriptors (%dx%d) in %.1f s (%.1f ms/scan)\n', ...
       num_queries, size(data_sinofft{1}, 1), size(data_sinofft{1}, 2), t_radon, 1000 * t_radon / num_queries);

num_node_enough_apart = 50;
keyframe_gap = 1;
middle_thres = 0.001;
thresholds = [linspace(0, middle_thres, 50), linspace(middle_thres, 0.01, 50)];
% the upstream range [0, 0.01] (tuned for 5-6 k-scan MulRan sequences) is extended so that
% the PR curve reaches recall 1 also on other data; the upstream points are a subset
thresholds = unique([thresholds, linspace(0.01, 0.2, 96)]);
num_thresholds = numel(thresholds);

exp_poses = []; exp_sinofft = {};
q_idx = []; q_nearest = []; q_mindist = []; q_realdist = []; q_closest = [];
t1 = tic; n_cmp = 0;
for query_idx = 1:num_queries - 1
    query_sinofft = data_sinofft{query_idx};
    query_sinofft = (query_sinofft - mean(query_sinofft(:))) / std(query_sinofft(:));
    query_pose = data_poses(query_idx, :);
    exp_sinofft{end+1} = query_sinofft;
    exp_poses = [exp_poses; query_pose];
    if (rem(query_idx, keyframe_gap) ~= 0), continue; end
    if (length(exp_sinofft) < num_node_enough_apart), continue; end
    can_sinofft = exp_sinofft(1:end-(num_node_enough_apart-1));
    maxval = 0; candnum = 0;
    for cands = 1:size(can_sinofft, 2)
        [fftresult, tmpval] = fast_dft(query_sinofft, can_sinofft{1, cands});
        if (maxval < tmpval), maxval = tmpval; candnum = cands; end
    end
    n_cmp = n_cmp + size(can_sinofft, 2);
    nearest_idx = candnum;
    [fftresult, tmpval] = fast_dft(query_sinofft, query_sinofft);
    min_dist = real(tmpval - maxval) / 1000;           % mutable threshold distance
    real_dist = dist_btn_pose(query_pose, exp_poses(nearest_idx, :));
    cand_poses = exp_poses(1:numel(can_sinofft), :);
    closest = min(sqrt(sum((cand_poses - query_pose).^2, 2)));
    q_idx(end+1) = query_idx; q_nearest(end+1) = nearest_idx;
    q_mindist(end+1) = min_dist; q_realdist(end+1) = real_dist; q_closest(end+1) = closest;
end
t_match = toc(t1);
printf('[octave] %d queries, %d descriptor comparisons in %.1f s\n', numel(q_idx), n_cmp, t_match);

if ~exist(out_dir, 'dir'), mkdir(out_dir); end
csvwrite(fullfile(out_dir, 'octave_queries.csv'), [q_idx' q_nearest' q_mindist' q_realdist' q_closest']);
for revisit_criteria = criteria
    num_hits = zeros(1, num_thresholds); num_false_alarms = num_hits;
    num_correct_rejections = num_hits; num_misses = num_hits;
    for k = 1:numel(q_idx)
        revisitness = q_closest(k) < revisit_criteria;
        for thres_idx = 1:num_thresholds
            if (q_mindist(k) > thresholds(thres_idx))
                if (revisitness == 0)
                    num_correct_rejections(thres_idx) += 1;
                else
                    num_misses(thres_idx) += 1;
                end
            else
                if (q_realdist(k) < revisit_criteria)
                    num_hits(thres_idx) += 1;
                else
                    num_false_alarms(thres_idx) += 1;
                end
            end
        end
    end
    P = num_hits ./ (num_hits + num_false_alarms);
    Rc = num_hits ./ (num_hits + num_misses);
    F1 = 2 * P .* Rc ./ (P + Rc); F1(isnan(F1)) = 0;
    [f1max, bi] = max(F1);
    top1_ok = mean(q_realdist(q_closest < revisit_criteria) < revisit_criteria);
    printf('[octave] criterion %2d m: revisit queries %d/%d, top-1 correct on revisits %.3f, max F1 %.3f (P %.3f R %.3f at thr %.4f)\n', ...
           revisit_criteria, sum(q_closest < revisit_criteria), numel(q_idx), top1_ok, f1max, P(bi), Rc(bi), thresholds(bi));
    save_path = fullfile(out_dir, sprintf('octave within %dm', revisit_criteria));
    if ~exist(save_path, 'dir'), mkdir(save_path); end
    save(fullfile(save_path, 'nCorrectRejections.mat'), 'num_correct_rejections');
    save(fullfile(save_path, 'nMisses.mat'), 'num_misses');
    save(fullfile(save_path, 'nHits.mat'), 'num_hits');
    save(fullfile(save_path, 'nFalseAlarms.mat'), 'num_false_alarms');
    printf('OCTAVE_F1 %d %.4f\n', revisit_criteria, f1max);
end
