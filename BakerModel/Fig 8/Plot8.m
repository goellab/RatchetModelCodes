par = [0.025,8,0.5,3.5,1.25];
T = linspace(0,100,1000);
[t, y] = Baker(T, par);
p = y(:,1);

% mu=14.75, sd=0.6 for plot 8a & mu=42,sd=12 for plot 8b. 
mu=14.75;
sd=0.6;
x = linspace(0,100,1000);
fn = gauss(x, mu, sd);

plot(t, p, 'k');
hold on
plot(x, fn, 'k--')

% % plot 8a
plot(14.8100000000000,	0.990049833749168, 'k*');
plot(14.9100000000000,	0.931358402111352, 'k*');
plot(14.7100000000000,	0.995565417483093, 'k*');
plot(14.6100000000000,	0.947011119125255, 'k*');

% % plot 8b
% plot(38.7000000000000,	0.927163827811753, 'k*');
% plot(45.9000000000000,	0.899761995567654, 'k*');
% plot(43,	0.993079612490316, 'k*');
% plot(45.6000000000000,	0.913931185271228, 'k*');

hold off
legend("Baker Model", "Gauss Function")
xlabel("time (hours)")
ylabel("Representative Functions")
% Erase xlim for plot 8b
xlim([10, 24])

xnew = mu-0.4*sd:0.1:mu+0.4*sd;

iterations=10;
samplesize=4;
data = zeros(iterations, samplesize);
idx = zeros(iterations, samplesize);
filename = zeros(1, iterations);

for i=1:iterations
    [data(i, :), idx(i,:)] = datasample(xnew, samplesize, Replace=false);
end

dataFn = gauss(data,mu, sd);

% rng default
for i = 1:iterations 
    D = [data(i, :)', dataFn(i, :)']; 
    variable_name = sprintf('D%d', i);
    assignin('base', variable_name, D);
end


% Perturbation time is 20.0 for plot 8a and 60.0 for plot 8b
function [tspan, y] = Baker(tspan, params)
    alpha1 = params(1);
    alpha2 = params(2);
    alpha3 = params(3);
    alpha4 = params(4);
    gamma = params(5);
 
    p0 = 1e-3;
    a0 = 1e-3;
    tspan = linspace(tspan(1), tspan(end), numel(tspan));

    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    perturbation_time = 20.0;
    perturbation_value = 0.3;

    [tspan_before, y_before] = ode45(@Bode, tspan(tspan <= perturbation_time), [p0; a0], options);

    y_before(end, 1) = y_before(end, 1) + perturbation_value;

    [tspan_after, y_after] = ode45(@Bode, tspan(tspan > perturbation_time), y_before(end, :), options);

    tspan= [0.693*tspan_before; 0.693*tspan_after];
    y = [y_before; y_after];

    
    function dydt = Bode(t, y)
        p = y(1);
        a = y(2);
        
        dpdt = -gamma * p + (alpha1 + alpha2 * p^2 / (1 + p^2)) / (1 + a^2);
        dadt = -a + alpha4 * p^2 / (alpha3^2 + p^2);

        dydt = [dpdt; dadt];
    end

end

function f = gauss(x,mu,sd)
    f = exp(-((x - mu)./sd).^2);
end
