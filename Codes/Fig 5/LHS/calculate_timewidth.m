import functions.Bkr.*;

input_filename = input('Please write input filename: ', 's');
data = readmatrix(input_filename);
results = [];
for i = 1:size(data, 1)
    params = data(i, 1:5);
    res = calc_timescale(params);
    if ~isempty(res)
        results = [results; res];
    end
end
output_filename = input('Please write output filename: ', 's');
writematrix(results, output_filename);



function [result] = calc_timescale(parameters)
    [t, y] = Bkr(parameters); 
    pv = y(:, 1); trig=0.3;tau=0.19;
    lastpv = round(pv(end), 4); result = [];
    if (lastpv < 5e-2) && (max(pv) > 0.35)
        spike_indices = find(pv > trig);
        spike_s = t(spike_indices(1));
        spike_e = t(spike_indices(end));
        spw = (spike_e - spike_s)/tau;
        if spw > 6.0 && spw <= 168
            result = [result; parameters, spw]; 
        end
    end
end

