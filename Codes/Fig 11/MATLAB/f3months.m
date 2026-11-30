beep off;

[t, y] = newBkr_f3months();
tunit = 0.19*24*30;                   

figure;
plot(t/tunit, y(:,1), "k", "LineWidth",2)
ylabel("$p$", "Interpreter","latex")
xlabel("time (months)")
set(gca,"FontSize", 20)

figure;
plot(t/tunit, y(:,3), "k", "LineWidth",2)
yline(4, 'k--')                       
ylabel("$\alpha_4$", "Interpreter","latex")
xlabel("time (months)")
set(gca,"FontSize", 20)

figure;
plot(t/tunit, y(:,4), "k", "LineWidth",2)
yline(1, 'k--')                   
ylabel("$f$", "Interpreter","latex")
xlabel("time (months)")
ylim([0 5.5])
set(gca,"FontSize", 20)


function [tspan, y] = newBkr_f3months()
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5;
    alp4_max = 5; alp4_pth = 4;
    tau_up = 1; tau_down = 8;
    eps1 = 7.5e-2; eps2 = 3e-3; fmin = 1; fstd = 5;     
    f_freeze = fmin;                                   
    totT = 4500;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.02; a_init = 0.03; alpha4_init = 3.5; f_init = 5;

    pv1 = 0.08; pv2 = 0.3;
    kicks = [ 410.4      pv1 1
              820.8      pv1 1
              1231.2     pv2 0
              1641.6     pv1 1
              2052       pv1 1
              2462.4     pv2 0
              2872.8     pv1 1
              3283.2     pv1 1
              3693.6     pv2 0
              4104       pv1 1 ];
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    persistent triggered going_up
    triggered = false;
    going_up = true;

    dpdt_threshold = 1e-4;
    function dydt = Bode(t, y)
        persistent dpdt_prev
        if isempty(dpdt_prev)
            dpdt_prev = 0;
        end

        p = y(1);
        a = y(2);
        alpha4 = y(3);
        f = y(4);

        dpdt = -gam * p + alp1 / (1 + f * a.^2) + (alp2 * p.^2 / (1 + p.^2)) / (1 + a.^2);
        dadt = -a + alpha4 * p.^2 / (alp3^2 + p.^2);

        
        if ~triggered && (dpdt_prev < -dpdt_threshold) && (dpdt > dpdt_threshold)
            triggered = true;
            going_up = true;
        end

        dpdt_prev = dpdt;

        if triggered
            if going_up
                dalpdt = (alp4_max - alpha4) / tau_up;
                if alpha4 >= alp4_max - 0.001
                    going_up = false;
                end
            else
                dalpdt = (alpha4_init - alpha4) / tau_down;
                if alpha4 <= alpha4_init + 0.001
                    triggered = false;
                end
            end
        else
            dalpdt = (alpha4_init - alpha4) / tau_down;
        end
       
        if f <= f_freeze
            dfdt = 0;
        elseif alpha4 > alp4_pth
            dfdt = eps1 * (fmin - f);
        else
            dfdt = eps2 * (fstd - f);
        end

        dydt = [dpdt; dadt; dalpdt; dfdt];
    end

    edges = [kicks(:,1).', totT];
    [ts, ys] = ode45(@Bode, tspan(tspan<edges(1)), [p_init; a_init; alpha4_init; f_init], options);
    tspan_out = ts;  y = ys;
    for k = 1:size(kicks,1)
        y0 = y(end,:);
        y0(1) = y0(1) + kicks(k,2);                          
        gate  = kicks(k,3);
        seg = tspan(tspan>=edges(k) & tspan<edges(k+1));
        [tk, yk] = ode45(@Bode, seg, y0, options);
        tspan_out = [tspan_out; tk];  y = [y; yk];
    end
    tspan = tspan_out;
end
