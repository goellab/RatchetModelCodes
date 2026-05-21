N = [100,500,1000,5000,10000,50000,100000];
for i=1:length(N) 
    alpha1_list = lhs_sampling(0.01,0.1,N(i));
    alpha2_list = lhs_sampling(1,20,N(i));
    alpha3_list = lhs_sampling(0.05,1,N(i));
    alpha4_list = lhs_sampling(1,10,N(i));
    gamma_list = lhs_sampling(1,2,N(i));

    T = table(alpha1_list, alpha2_list, alpha3_list, alpha4_list, gamma_list, ...
            'VariableNames', {'a1', 'a2', 'a3', 'a4', 'g'});

    filename = sprintf('lhs_%d.csv', N(i));
    writetable(T, filename, 'Delimiter', ',', 'WriteVariableNames', true);

end


function samples = lhs_sampling(min_val, max_val, n)
    intervals = linspace(min_val, max_val, n+1);
    samples = zeros(n,1);
    for k = 1:n
        samples(k) = rand() * (intervals(k+1) - intervals(k)) + intervals(k);
    end
    samples = samples(randperm(n)); 
end
