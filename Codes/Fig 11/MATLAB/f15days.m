beep off;

a4rule = "ode";
[t, y] = newBkr_f15days(a4rule);
tunit = 0.19*24;                    
figure;
plot(t/tunit, y(:,1), "k", "LineWidth",2)
ylabel("$p$", "Interpreter","latex")
xlabel("time (days)")
set(gca,"FontSize", 20)

figure;
plot(t/tunit, y(:,3), "k", "LineWidth",2)
yline(4, 'k--')                      
ylabel("$\alpha_4$", "Interpreter","latex")
xlabel("time (days)")
set(gca,"FontSize", 20)

figure;
plot(t/tunit, y(:,4), "k", "LineWidth",2)
yline(1.1, 'k--')                   % f is frozen at or below this
ylabel("$f$", "Interpreter","latex")
xlabel("time (days)")
ylim([0 5.5])
set(gca,"FontSize", 20)


function [tspan, y] = newBkr_f15days(a4rule)
    alp2 = 8; alp1 = 0.05; gam = 1.25; alp3 = 0.5;
    alp4_max = 5; alp4_pth = 4;
    tau_up = 1; tau_down = 8; fmin=1;
    eps1 = 7.5e-2; eps2 = 3e-3; fstd = 5;      
    f_freeze = 1.1*fmin;                                   
    totT = 1400;
    tspan = linspace(0, totT, totT * 10);

    p_init = 0.02; a_init = 0.03; alpha4_init = 3.5; f_init = 5;

    pv1 = 0.08; pv2 = 0.3;

    kicks = [ 68.4       pv1 1
              136.8001   pv1 1
              205.2001   pv1 1
              273.6001   pv2 0
              342.001    pv1 1
              410.4001   pv2 0
              478.8001   pv1 1
              547.2001   pv1 1
              615.6001   pv2 0
              684.001    pv1 1
              752.4001   pv1 1
              820.8001   pv1 1
              1000.000   pv2 0
              1068.4001  pv2 1
              1136.8001  pv2 1
              1205.2001  pv2 1
              1273.6001  pv2 1
              1342.0001  pv2 1 ];
    options = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);

    persistent triggered going_up
    triggered = false;
    going_up = true;

    dpdt_threshold = 1e-4;
    gate = 0;                 
    z_on = 0.5e-2;              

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

        if strcmp(a4rule, "ode")
            if gate * dpdt > z_on
                dalpdt = (alp4_max - alpha4) / tau_up;
            else
                dalpdt = (alpha4_init - alpha4) / tau_down;
            end
        else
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

    % integrate up to the first flare, then flare by flare
    edges = [kicks(:,1).', totT];
    [ts, ys] = ode45(@Bode, tspan(tspan<edges(1)), [p_init; a_init; alpha4_init; f_init], options);
    tspan_out = ts;  y = ys;
    for k = 1:size(kicks,1)
        y0 = y(end,:);
        y0(1) = y0(1) + kicks(k,2);                           % the flare
        gate  = kicks(k,3);
        seg = tspan(tspan>=edges(k) & tspan<edges(k+1));
        [tk, yk] = ode45(@Bode, seg, y0, options);
        tspan_out = [tspan_out; tk];  y = [y; yk];
    end
    tspan = tspan_out;
end
