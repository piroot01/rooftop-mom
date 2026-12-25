% matrixVectorProducts: The three ways to apply the Green's matrix to a vector, on square plates of 45 x 45 to
%   1440 x 1440 faces. They give the same result at a different cost:
%       'fft' is the classical product. It embeds the matrix into a circulant, about twice the size of the grid in both
%           directions, and pads the vector with zeros to that size.
%       'splitFFT' splits the frequencies of this circulant into the even and the odd ones in both directions. The four
%           subbands need FFTs of the grid size only.
%       'leanSplitFFT' takes the least memory: it computes the subbands one after another in the same arrays, from
%           spectra that hold every value once.
clc; clearvars; close all;

addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src'));

% The data may take 2 GB at most, and MATLAB 4 computational threads.
rooftopMoM.Resources.configure('memory', 2 * 2^30, 'threads', 4);
fprintf('Free memory %.1f GB, ceiling %.1f GB.\n\n', rooftopMoM.Resources.available() / 2^30, ...
    rooftopMoM.Resources.ceiling() / 2^30);

% Numbers of faces without a prime factor above 7 give the fastest FFTs.
faceCounts = [45, 90, 180, 360, 720, 1440];
products = {'fft', 'splitFFT', 'leanSplitFFT'};

unknownCounts = zeros(size(faceCounts));
[times, memories] = deal(zeros(numel(products), numel(faceCounts)));

for n = 1:numel(faceCounts)
    problem = rooftopMoM.Problem(rooftopMoM.Mesh(faceCounts(n), faceCounts(n), 0.05, 0.05), 2 * pi);
    unknownCounts(n) = problem.rooftopCount();
    input = complex(randn(unknownCounts(n), 1), randn(unknownCounts(n), 1));

    fprintf('%d x %d faces, %d unknowns\n', faceCounts(n), faceCounts(n), unknownCounts(n));

    for k = 1:numel(products)
        operator = rooftopMoM.Operator(problem, 'product', products{k});
        output = operator.apply(input);

        if k == 1
            reference = output;
        end

        % Every call of operator.apply creates its arrays anew. The solver uses this form of the product, which keeps
        % them for the next call and takes the vector in the shape of these arrays.
        applicator = operator.bufferedApplicator();
        grids = applicator.split(input);

        singleTime = measure_(@() operator.apply(input));
        times(k, n) = measure_(@() applicator.apply(grids));
        memories(k, n) = (operator.memory() + operator.workingMemory()) / 2^20;

        fprintf('    %-12s %7.2f ms alone, %7.2f ms in a solver, %6.1f MB, difference %.1e\n', products{k}, ...
            singleTime, times(k, n), memories(k, n), norm(output - reference) / norm(reference));

        % Free the spectra before the next product is built.
        clear operator applicator;
    end
end

figure;
tiledlayout(1, 2);
plot_(unknownCounts, times, 'time of one product in a solver (ms)', products);
plot_(unknownCounts, memories, 'memory of one product (MB)', products);

function time = measure_(product)
% measure_: Returns the median time of a product in ms, over at least 5 products and 0.2 s.

    times = [];

    while numel(times) < 5 || sum(times) < 200
        start = tic;
        output = product(); %#ok<NASGU>
        times(end + 1) = 1e3 * toc(start); %#ok<AGROW>

        % The buffered product writes into the memory of its last output, but only if nothing refers to it any more.
        clear output;
    end

    time = median(times);
end

function plot_(unknownCounts, values, label, products)
    nexttile;
    loglog(unknownCounts, values(1, :), '-o', unknownCounts, values(2, :), '-s', unknownCounts, values(3, :), '-^', ...
        'LineWidth', 2);
    xlabel('number of unknowns');
    ylabel(label);
    legend(products, 'Location', 'northwest');
    grid on;
end
