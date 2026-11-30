clear; clc;
import functions.calculate_timewidth.*;
rng(42, 'twister');

inputFile = 'lhs_50000BiFW.csv';
targetPerClass = 2000;
maxEvaluationsPerClass = 100000;
progressEvery = 1000;

bounds = [0.01 0.1; 2 15; 0.1 1; 1 10; 1 2];
baseSteps = [0.001 0.1 0.01 0.1 0.01];
nParams = size(bounds,1);

assert(isfile(inputFile), 'Cannot find input CSV: %s', inputFile);
df = readmatrix(inputFile);
assert(size(df,2) >= 6, 'Input must contain five parameters plus time width in column 6.');
df = df(all(isfinite(df(:,1:6)), 2), :);

d24   = df(df(:,6) <= 24, 1:6);
d2448 = df(df(:,6) > 24 & df(:,6) <= 48, 1:6);
d4872 = df(df(:,6) > 48 & df(:,6) <= 72, 1:6);
d72   = df(df(:,6) > 72, 1:6);

fprintf('Initial rows: <=24: %d | 24-48: %d | 48-72: %d | >72: %d\n', ...
    size(d24,1), size(d2448,1), size(d4872,1), size(d72,1));

classes = {d2448, d4872, d72};
labels = {'24_48', '48_72', 'over_72'};
lowers = [24, 48, 72];
uppers = [48, 72, Inf];
augmented = cell(1,3);

for c = 1:3
    rows = unique(classes{c}, 'rows', 'stable');
    if isempty(rows)
        warning('Class %s has no initial seeds; cannot start a local search.',labels{c});
        augmented{c} = rows;
        continue;
    end
    if size(rows,1) >= targetPerClass
        augmented{c} = rows(1:targetPerClass,:);
        continue;
    end
    output = nan(targetPerClass, 6);
    count = size(rows,1);
    output(1:count,:) = rows;
    used = containers.Map('KeyType','char','ValueType','logical');
    for j = 1:count
        used(paramKey(rows(j,1:nParams))) = true;
    end
    fprintf('\n=== Class %s: starting with %d / %d ===\n', labels{c}, count, targetPerClass);

    % A class-constrained random walk: advance only when its proposed
    % candidate is actually in this same time-width class.
    walk = rows(randi(count), 1:nParams);
    gridCenter = walk;
    gridIndex = 0;
    gridCombinations = [];
    evalCount = 0;
    acceptedByMethod = zeros(1,3);

    while count < targetPerClass && evalCount < maxEvaluationsPerClass
        method = mod(floor(evalCount/150), 3) + 1;
        % The local scale alternates to explore fine and larger neighborhoods.
        scaleOptions = [0.25 0.5 1 2 4 8];
        scale = scaleOptions(mod(floor(evalCount/900),numel(scaleOptions))+1);

        switch method
            case 1  % STRATEGY 1: adaptive Gaussian local perturbation
                parent = output(randi(count), 1:nParams);
                candidate = parent + randn(1,nParams).*baseSteps.*scale;

            case 2  % STRATEGY 2: directional five-point grid refinement
                % Traverse randomized five-point grid combinations around
                % a seed; do not materialize 5^5 grids for ALL seeds.
                if isempty(gridCombinations) || gridIndex >= size(gridCombinations,1)
                    gridCenter = output(randi(count), 1:nParams);
                    [a,b,c3,d,e] = ndgrid(-2:2,-2:2,-2:2,-2:2,-2:2);
                    gridCombinations = [a(:) b(:) c3(:) d(:) e(:)];
                    gridCombinations = gridCombinations(randperm(size(gridCombinations,1)),:);
                    gridIndex = 0;
                end
                gridIndex = gridIndex + 1;
                candidate = gridCenter + gridCombinations(gridIndex,:).*baseSteps.*scale;

            case 3  % STRATEGY 3: class-constrained random walk
                if mod(evalCount,150) == 0
                    walk = output(randi(count), 1:nParams);
                end
                candidate = walk + randn(1,nParams).*baseSteps.*scale;
        end

        % Respect parameter bounds. Values at the boundary are allowed.
        candidate = max(bounds(:,1)', min(bounds(:,2)', candidate));
        evalCount = evalCount + 1;
        key = paramKey(candidate);
        if isKey(used,key)
            continue;
        end
        used(key) = true; % Prevent repeated evaluation of the same vector.

        try
            result = calculate_timewidth(candidate);
        catch ME
            if evalCount <= 5
                warning('Evaluation error: %s', ME.message);
            end
            continue;
        end
        if ~isnumeric(result) || isempty(result) || numel(result) < 6
            continue;
        end
        result = result(:)';
        tw = result(6);
        if ~isscalar(tw) || ~isfinite(tw)
            continue;
        end
        isInClass = (tw > lowers(c)) && (tw <= uppers(c));
        if ~isInClass
            continue;
        end

        count = count + 1;
        output(count,:) = [candidate, tw];
        acceptedByMethod(method) = acceptedByMethod(method) + 1;
        if method == 3
            walk = candidate;  % This preserves the target class during the walk.
        end
        if mod(count,100) == 0 || count == targetPerClass
            fprintf('  %s: %d/%d accepted after %d evaluations\n', ...
                labels{c},count,targetPerClass,evalCount);
        end
        if mod(evalCount,progressEvery) == 0
            fprintf('  Search attempts: %d\n',evalCount);
        end
    end

    augmented{c} = output(1:count,:);
    outfile = sprintf('balanced_%s.csv',labels{c});
    writematrix(augmented{c},outfile);
    fprintf('Saved %s: %d rows (local=%d, grid=%d, walk=%d new)\n', ...
        outfile,count,acceptedByMethod(1),acceptedByMethod(2),acceptedByMethod(3));
    if count < targetPerClass
        warning('Class %s found only %d valid distinct rows in %d attempts. Increase maxEvaluationsPerClass or improve exploration.', ...
            labels{c},count,evalCount);
    end
end


writematrix(d24,'unchanged_under_24.csv');
combined = [d24; augmented{1}; augmented{2}; augmented{3}];
writematrix(combined,'balanced_all_classes.csv');
fprintf('\nFINAL COUNTS: <=24: %d | 24-48: %d | 48-72: %d | >72: %d\n', ...
    size(d24,1),size(augmented{1},1),size(augmented{2},1),size(augmented{3},1));
fprintf('Saved balanced_all_classes.csv\n');

function key = paramKey(x)
key = sprintf('%.12g|', x);
end
