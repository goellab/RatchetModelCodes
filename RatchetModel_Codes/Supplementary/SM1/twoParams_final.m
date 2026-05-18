a1 = linspace(0.025,0.1,100);
a2 = linspace(5,20,200);
a3 = 0.5;
a4 = 3.5;
g = 1.25;
pstar=0.0235;astar=0.077;
threshold=5e-2;
Params = [];
for i=1:length(a1)
    for j=1:length(a2)
        disp([a1(i), a2(j), a3, a4, g])
        [t, y] = BkrBistableFlare(a1(i), a2(j), a3, a4, g);
        
        if y(end,1)-pstar < threshold
	        Params = [Params;a1(i),a2(j)];
        end
    end
end
        
writematrix(Params, "twoParams_final2.csv")

function [tspan, y] = BkrBistableFlare(alp1,alp2,alp3,alp4,gam)
    tspan = linspace(0, 100, 1000);

    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    function dydt = Bode(t, y)
        p = y(1);
        a = y(2);

        dpdt = -gam * p + (alp1 + alp2*p^2/(1 + p^2))/(1 + a^2);
        dadt = -a + alp4*p^2/(alp3^2 + p^2);
        dydt = [dpdt; dadt];
    end

    perturbation_time = 8.0;
    perturbation_value1 = 0.3;
    perturbation_value2 = 0;


    [tspan_before, y_before] = ode45(@Bode, tspan(tspan <= perturbation_time), [0.02; 0.03], options);

    y_before(:,1) = y_before(end,1);
    y_before(:,2) = y_before(end,2);

    y_before(end, 1) = y_before(end, 1) + perturbation_value1;
    y_before(end, 2) = y_before(end, 2) - perturbation_value2;

    [tspan_after, y_after] = ode45(@Bode, tspan(tspan > perturbation_time), y_before(end, :), options);

    tspan= [tspan_before; tspan_after];
    y = [y_before; y_after];

end