function [t, y] = Bkr(pars,pv)
    p_init = 1e-3; 
    a_init = 1e-3;
    T = 100; 
    tspan = linspace(0, T, T * 10); 
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
    function dydt = Bode(t, y, pars)
        alp1 = pars(1); 
        alp2 = pars(2); 
        alp3 = pars(3); 
        alp4 = pars(4); 
        gam = pars(5);
        
        p = y(1);
        a = y(2);
        dpdt = -gam * p + (alp1 + alp2 * p^2 / (1 + p^2)) / (1 + a^2);
        dadt = -a + alp4 * p^2 / (alp3^2 + p^2);
        dydt = [dpdt; dadt];
    end
    perturbation_time = 0.3*T;
    perturbation_value = 0.3; 
    [ts, yb] = ode45(@(t, y) Bode(t, y, pars), tspan(tspan <= perturbation_time), [p_init; a_init], options);
    yb(:,1) = yb(end,1); yb(:,2) = yb(end,2);
    yb(end, 1) = yb(end, 1) + perturbation_value;
    yb(end, 2) = yb(end, 2) - pv;
    [ta, ya]= ode45(@(t, y) Bode(t, y, pars), tspan(tspan > perturbation_time & tspan<T), [yb(end,1); yb(end,2)], options);
    t = [ts; ta]; y = [yb; ya];
end


