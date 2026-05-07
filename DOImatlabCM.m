% DOImatlabCM.m
% Data wrangling and preprocessing for PL->DRN GCaMP recordings.
% Two-group design: DOI vs vehicle.
% Each animal has 2 baseline (BL) and 2 post-drug (DOI or veh) sessions.

disp('Step 1: Load and parse file list');

files = dir('csvfiles/*.csv');
if isempty(files)
    error('No CSV files found in csvfiles/. Check your working directory.');
end

% --- Parse filename metadata --------------------------------------------
% Expected naming convention: AnimalID_ConditionN_*.csv
% e.g., M01_BL1_..., M01_DOI1_..., M02_veh2_...
for i = 1:length(files)
    name  = files(i).name;
    parts = split(name, '_');

    if length(parts) < 3
        error('Unexpected filename format: %s. Expected AnimalID_ConditionN_ExpName.csv', name);
    end

    animal = parts{1};
    cond   = parts{2};
    % Strip .csv extension from experiment name if it lands in parts{3}
    expname = strrep(parts{3}, '.csv', '');

    if startsWith(cond, 'BL')
        type = 'BL';
        num  = str2double(cond(3:end));
    elseif startsWith(cond, 'DOI')
        type = 'DOI';
        num  = str2double(cond(4:end));
    elseif startsWith(cond, 'veh')
        type = 'veh';
        num  = str2double(cond(4:end));
    else
        error('Unrecognized condition label "%s" in file: %s', cond, name);
    end

    fileinfo(i).animal  = animal;
    fileinfo(i).type    = type;
    fileinfo(i).number  = num;
    fileinfo(i).file    = name;
    fileinfo(i).expname = expname;
end

% --- Extract experiment name and create output subfolder ----------------
exp_names = unique({fileinfo.expname});
if length(exp_names) > 1
    warning('Multiple experiment names found: %s. Using first: %s', ...
        strjoin(exp_names, ', '), exp_names{1});
end
expname   = exp_names{1};
Folder    = fullfile(Folder, expname);
if ~exist(Folder, 'dir')
    mkdir(Folder);
    fprintf('  Created results folder: %s\n', Folder);
end

% --- Assign group labels per animal -------------------------------------
animals = unique({fileinfo.animal});

for a = 1:length(animals)
    animal = animals{a};
    idx    = strcmp({fileinfo.animal}, animal);
    sessions = fileinfo(idx);

    DATA(a).id = animal;

    if any(strcmp({sessions.type}, 'DOI'))
        DATA(a).group = 'DOI';
    elseif any(strcmp({sessions.type}, 'veh'))
        DATA(a).group = 'veh';
    else
        error('Animal %s has no drug session (DOI or veh).', animal);
    end
end

% --- Load and preprocess each session -----------------------------------
disp('Step 2: Preprocess sessions');

for a = 1:length(animals)
    animal   = animals{a};
    idx      = strcmp({fileinfo.animal}, animal);
    sessions = fileinfo(idx);

    % Sort sessions by type then number for consistent ordering
    [~, order] = sortrows([strcmp({sessions.type},'DOI')' + strcmp({sessions.type},'veh')'*2, ...
                           [sessions.number]'], [1 2]);
    sessions = sessions(order);

    for s = 1:length(sessions)
        raw = readmatrix(fullfile('csvfiles', sessions(s).file));
        S   = preprocessFP(raw, sr);

        % Add metadata to S before assigning into struct array —
        % all assignments must have identical fields to avoid dissimilar struct error
        S.type   = sessions(s).type;
        S.number = sessions(s).number;

        DATA(a).session(s) = S;

        fprintf('  Loaded %s | %s%d | r(405,465)=%.2f\n', ...
            animal, sessions(s).type, sessions(s).number, S.r405_465);
    end
end

% --- Z-score all sessions to pooled BL1 + BL2 ---------------------------
disp('Step 3: Normalize to baseline');

for a = 1:length(DATA)
    baseline_vals = [];
    for s = 1:length(DATA(a).session)
        if strcmp(DATA(a).session(s).type, 'BL')
            baseline_vals = [baseline_vals; DATA(a).session(s).dFF];
        end
    end

    if isempty(baseline_vals)
        error('Animal %s has no BL sessions for normalization.', DATA(a).id);
    end

    mu    = mean(baseline_vals, 'omitnan');
    sigma = std(baseline_vals,  'omitnan');

    if sigma == 0
        error('Animal %s: baseline std is zero. Check raw data.', DATA(a).id);
    end

    for s = 1:length(DATA(a).session)
        DATA(a).session(s).z = (DATA(a).session(s).dFF - mu) ./ sigma;
    end
end

% --- Transient frequency per session ------------------------------------
% A transient is defined as a contiguous period where z > sig_crit.
% Frequency = number of transients / recording duration (minutes).
disp('Step 4: Transient frequency');

for a = 1:length(DATA)
    for s = 1:length(DATA(a).session)
        z    = DATA(a).session(s).z;
        dur  = length(z) / sr / 60;   % duration in minutes

        % Threshold crossings — find start of each transient
        above    = z > sig_crit;
        above(isnan(above)) = 0;
        crossings = diff([0; above(:)]);
        n_transients = sum(crossings == 1);

        DATA(a).session(s).n_transients = n_transients;
        DATA(a).session(s).transient_freq = n_transients / dur;   % per minute
    end
end

% Summarise per animal: mean freq across BL sessions and drug sessions
disp('  Animal | BL freq (/min) | Drug freq (/min)');
for a = 1:length(DATA)
    drug_type = DATA(a).group;

    bl_freqs   = [];
    drug_freqs = [];

    for s = 1:length(DATA(a).session)
        stype = DATA(a).session(s).type;
        if strcmp(stype, 'BL')
            bl_freqs(end+1) = DATA(a).session(s).transient_freq;
        elseif strcmp(stype, drug_type)
            drug_freqs(end+1) = DATA(a).session(s).transient_freq;
        end
    end

    DATA(a).mean_bl_freq   = mean(bl_freqs);
    DATA(a).mean_drug_freq = mean(drug_freqs);

    fprintf('  %s | BL: %.2f | %s: %.2f\n', ...
        DATA(a).id, DATA(a).mean_bl_freq, drug_type, DATA(a).mean_drug_freq);
end

% --- Collect per-animal frequency into group vectors for plotting --------
% Each element = one animal. Paired: BL_freq(i) and drug_freq(i) are same animal.
DOI_bl_freq   = [];
DOI_drug_freq = [];
DOI_ids       = {};

veh_bl_freq   = [];
veh_drug_freq = [];
veh_ids       = {};

for a = 1:length(DATA)
    if strcmp(DATA(a).group, 'DOI')
        DOI_bl_freq(end+1)   = DATA(a).mean_bl_freq;
        DOI_drug_freq(end+1) = DATA(a).mean_drug_freq;
        DOI_ids{end+1}       = DATA(a).id;
    elseif strcmp(DATA(a).group, 'veh')
        veh_bl_freq(end+1)   = DATA(a).mean_bl_freq;
        veh_drug_freq(end+1) = DATA(a).mean_drug_freq;
        veh_ids{end+1}       = DATA(a).id;
    end
end

% --- Build per-animal mean traces before group averaging ----------------
% Average DOI1+DOI2 (or veh1+veh2) within each animal first,
% then stack animals so each row = one animal (preserves true N).
disp('Step 5: Build group matrices');

DOI_matrix = [];
veh_matrix = [];

% Determine common length across all drug sessions to handle minor
% length differences from resampling (trim to shortest).
all_lengths_DOI = [];
all_lengths_veh = [];
for a = 1:length(DATA)
    for s = 1:length(DATA(a).session)
        t = DATA(a).session(s).type;
        if strcmp(t,'DOI'), all_lengths_DOI(end+1) = length(DATA(a).session(s).z); end
        if strcmp(t,'veh'), all_lengths_veh(end+1) = length(DATA(a).session(s).z); end
    end
end

% Diagnostics — print before erroring so you can see what was found
fprintf('  DOI sessions found: %d\n', length(all_lengths_DOI));
fprintf('  veh sessions found: %d\n', length(all_lengths_veh));
disp('  Group labels assigned:');
for a = 1:length(DATA)
    fprintf('    %s -> %s\n', DATA(a).id, DATA(a).group);
end

if isempty(all_lengths_DOI)
    error('No DOI sessions found in DATA. Check fileinfo parsing and group assignment.');
end
if isempty(all_lengths_veh)
    warning('No veh sessions found — skipping vehicle group.');
end

len_DOI = min(all_lengths_DOI);
if ~isempty(all_lengths_veh)
    len_veh = min(all_lengths_veh);
else
    len_veh = [];
end

% IDs collected here to guarantee alignment with matrix rows
DOI_matrix_ids = {};
veh_matrix_ids = {};

for a = 1:length(DATA)
    doi_traces = [];
    veh_traces = [];

    for s = 1:length(DATA(a).session)
        z = DATA(a).session(s).z;
        if strcmp(DATA(a).session(s).type, 'DOI')
            doi_traces = [doi_traces, z(1:len_DOI)];
        elseif strcmp(DATA(a).session(s).type, 'veh') && ~isempty(len_veh)
            veh_traces = [veh_traces, z(1:len_veh)];
        end
    end

    if ~isempty(doi_traces)
        DOI_matrix(end+1,:)   = mean(doi_traces, 2)';
        DOI_matrix_ids{end+1} = DATA(a).id;
    end
    if ~isempty(veh_traces)
        veh_matrix(end+1,:)   = mean(veh_traces, 2)';
        veh_matrix_ids{end+1} = DATA(a).id;
    end
end

fprintf('  DOI group: %d animals\n', size(DOI_matrix,1));
fprintf('  veh group: %d animals\n', size(veh_matrix,1));

% --- Build time vectors --------------------------------------------------
t_DOI = (0:len_DOI-1) / sr;
if ~isempty(len_veh)
    t_veh = (0:len_veh-1) / sr;
end

% --- Compute group stats -------------------------------------------------
n_DOI    = sum(~isnan(DOI_matrix), 1);
mean_DOI = mean(DOI_matrix, 1, 'omitnan');
sem_DOI  = std(DOI_matrix, 0, 1, 'omitnan') ./ sqrt(n_DOI);

if ~isempty(veh_matrix)
    n_veh    = sum(~isnan(veh_matrix), 1);
    mean_veh = mean(veh_matrix, 1, 'omitnan');
    sem_veh  = std(veh_matrix, 0, 1, 'omitnan') ./ sqrt(n_veh);
end

% --- Export per-animal drug traces to CSV for external plotting ----------
% Format: first column = time (s), subsequent columns = one animal per column.
% Traces are interpolated to export_rows evenly spaced points.
% A single shared time vector (0 to 5 min) is used for both groups so
% time columns are identical in DOI and veh CSVs.
disp('Exporting trace matrices...');

export_rows  = 100;                                    % rows in exported CSV
t_export     = linspace(0, 5, export_rows)';          % shared 0-5 min time vector

% DOI group
if ~isempty(DOI_matrix)
    try
        % Fill NaNs row by row before downsampling
        doi_filled = DOI_matrix;
        for ai = 1:size(doi_filled, 1)
            row = doi_filled(ai, :);
            idx = find(~isnan(row));
            if length(idx) > 1
                doi_filled(ai, :) = interp1(idx, row(idx), 1:length(row), 'linear', 'extrap');
            end
        end

        doi_ds = interp1(t_DOI'/60, doi_filled', t_export, 'linear')';

        % Replace any remaining NaNs with nearest valid value
        for ai = 1:size(doi_ds, 1)
            row = doi_ds(ai, :);
            nan_idx = isnan(row);
            if any(nan_idx) && any(~nan_idx)
                valid_idx = find(~nan_idx);
                row(nan_idx) = interp1(valid_idx, row(valid_idx), find(nan_idx), 'nearest', 'extrap');
                doi_ds(ai, :) = row;
            end
        end

        doi_save_path = fullfile(Folder, sprintf('%s_DOI_traces.csv', expname));
        doi_header    = [{'time_min'}, DOI_matrix_ids];
        doi_export    = array2table([t_export, doi_ds'], 'VariableNames', doi_header);
        writetable(doi_export, doi_save_path);
        fprintf('  Saved: %s (%d rows, %d animals)\n', doi_save_path, export_rows, size(doi_ds,1));
    catch ME
        fprintf('  ERROR saving DOI traces: %s\n', ME.message);
    end
end

% Vehicle group
if ~isempty(veh_matrix)
    try
        veh_filled = veh_matrix;
        for ai = 1:size(veh_filled, 1)
            row = veh_filled(ai, :);
            idx = find(~isnan(row));
            if length(idx) > 1
                veh_filled(ai, :) = interp1(idx, row(idx), 1:length(row), 'linear', 'extrap');
            end
        end

        veh_ds = interp1(t_veh'/60, veh_filled', t_export, 'linear')';

        for ai = 1:size(veh_ds, 1)
            row = veh_ds(ai, :);
            nan_idx = isnan(row);
            if any(nan_idx) && any(~nan_idx)
                valid_idx = find(~nan_idx);
                row(nan_idx) = interp1(valid_idx, row(valid_idx), find(nan_idx), 'nearest', 'extrap');
                veh_ds(ai, :) = row;
            end
        end

        veh_save_path = fullfile(Folder, sprintf('%s_veh_traces.csv', expname));
        veh_header    = [{'time_min'}, veh_matrix_ids];
        veh_export    = array2table([t_export, veh_ds'], 'VariableNames', veh_header);
        writetable(veh_export, veh_save_path);
        fprintf('  Saved: %s (%d rows, %d animals)\n', veh_save_path, export_rows, size(veh_ds,1));
    catch ME
        fprintf('  ERROR saving veh traces: %s\n', ME.message);
    end
end

% --- Plot individual sessions per animal (for QC / session exclusion) ---
disp('Step 6: Plot individual sessions');

% Colors per session type: rows = session 1 and 2
colors_BL  = [0.2 0.4 0.8; 0.5 0.7 1.0];
colors_DOI = [0.8 0.1 0.1; 1.0 0.5 0.3];
colors_veh = [0.3 0.3 0.3; 0.6 0.6 0.6];

% Create output folder for figures
fig_dir = fullfile(Folder, 'session_figures');
if ~exist(fig_dir, 'dir')
    mkdir(fig_dir);
end

for a = 1:length(DATA)
    drug_type = DATA(a).group;   % 'DOI' or 'veh'

    % --- Baseline figure -------------------------------------------------
    fig_bl = figure('Color','w','Visible','off', ...
        'Name', sprintf('%s - BL sessions', DATA(a).id));
    hold on;
    legend_entries = {};

    for s = 1:length(DATA(a).session)
        if ~strcmp(DATA(a).session(s).type, 'BL'), continue; end
        snum = DATA(a).session(s).number;
        c    = colors_BL(min(snum,2), :);
        plot(DATA(a).session(s).time, DATA(a).session(s).z, ...
            'Color', c, 'LineWidth', 1.5);
        legend_entries{end+1} = sprintf('BL%d', snum);
    end

    xlabel('Time (s)'); ylabel('z-score');
    title(sprintf('%s (%s) - Baseline sessions', DATA(a).id, drug_type));
    legend(legend_entries, 'Location', 'best');
    box off;

    saveas(fig_bl, fullfile(fig_dir, sprintf('%s_BL_sessions.png', DATA(a).id)));
    close(fig_bl);

    % --- Drug figure -----------------------------------------------------
    fig_drug = figure('Color','w','Visible','off', ...
        'Name', sprintf('%s - %s sessions', DATA(a).id, drug_type));
    hold on;
    legend_entries = {};

    for s = 1:length(DATA(a).session)
        stype = DATA(a).session(s).type;
        if ~strcmp(stype, drug_type), continue; end
        snum = DATA(a).session(s).number;
        if strcmp(stype,'DOI')
            c = colors_DOI(min(snum,2), :);
        else
            c = colors_veh(min(snum,2), :);
        end
        plot(DATA(a).session(s).time, DATA(a).session(s).z, ...
            'Color', c, 'LineWidth', 1.5);
        legend_entries{end+1} = sprintf('%s%d', stype, snum);
    end

    xlabel('Time (s)'); ylabel('z-score');
    title(sprintf('%s (%s) - Drug sessions', DATA(a).id, drug_type));
    legend(legend_entries, 'Location', 'best');
    box off;

    saveas(fig_drug, fullfile(fig_dir, sprintf('%s_%s_sessions.png', DATA(a).id, drug_type)));
    close(fig_drug);

    fprintf('  Saved figures for %s\n', DATA(a).id);
end

% --- Plot group mean traces with SEM shading ----------------------------
disp('Step 7: Plot group means');

% Convert time to minutes for plotting
t_DOI_min = t_DOI / 60;

figure('Color','w'); hold on;

% DOI mean line
plot(t_DOI_min, mean_DOI, 'r', 'LineWidth', 2);

% DOI SEM shading — only possible with >1 animal
if size(DOI_matrix, 1) > 1
    fill([t_DOI_min, fliplr(t_DOI_min)], ...
         [mean_DOI+sem_DOI, fliplr(mean_DOI-sem_DOI)], ...
         'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    leg_doi = {'DOI mean', 'DOI SEM'};
else
    fprintf('  Note: SEM not plotted for DOI (n=%d)\n', size(DOI_matrix,1));
    leg_doi = {'DOI mean'};
end

% Vehicle (only if data exists)
leg_veh = {};
if ~isempty(veh_matrix)
    t_veh_min = t_veh / 60;
    plot(t_veh_min, mean_veh, 'Color', [0.4 0.4 0.4], 'LineWidth', 2);
    leg_veh{end+1} = 'veh mean';
    if size(veh_matrix, 1) > 1
        fill([t_veh_min, fliplr(t_veh_min)], ...
             [mean_veh+sem_veh, fliplr(mean_veh-sem_veh)], ...
             [0.4 0.4 0.4], 'FaceAlpha', 0.2, 'EdgeColor', 'none');
        leg_veh{end+1} = 'veh SEM';
    else
        fprintf('  Note: SEM not plotted for veh (n=%d)\n', size(veh_matrix,1));
    end
end

xlabel('Time (min)');
ylabel('z-score');
title('PL \rightarrow DRN GCaMP: DOI vs Vehicle');
legend([leg_doi, leg_veh], 'Location', 'best');
box off;

disp('DOImatlabCM complete.');