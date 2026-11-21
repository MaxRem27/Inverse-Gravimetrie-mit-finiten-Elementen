% Binäre Optimierung durch Tauschen aktiver und inaktiver Zellen
% -------------------------------------------------------------------------------------------------

function activate = binOptim(N,n_iter,activate,K,l,num_act,rho_const)

  for k = 1:n_iter

    % Indices der aktiven und inaktiven Zellen
    act_index = find(activate==1);
    inact_index = find(activate==0);

    % Platzhalter zum Merken des besten Tausches
    best_improve = 0;
    optimal_act = 0;
    optimal_inact = 0;

    % Einmalige Berechnung statt einmal pro Iteration
    Ka = K*activate;

    % Bewertung jedes möglichen Tausches
    for j = 1:num_act
      q = act_index(j);                                                         % globale Zellnummer der aktuellen Zelle

      for i = 1:N^2-num_act
        p = inact_index(i);                                                     % globale Zellnummer der evtl. neuen Zelle

        % Berechnung des Fehlers nach Tausch
        %d = zeros(N^2,1);
        %d(q) = -1;
        %d(p) = 1;
        dKa = Ka(p) - Ka(q);
        dKd = K(p,p) - K(p,q) - (K(q,p) - K(q,q));
        dl = l(p) - l(q);

        improve = rho_const^2*dKa + 0.5*rho_const^2*dKd - rho_const*dl;         % Verbesserung im Fehlerfunktional

        % Update falls Fehler kleiner wird
        if improve < best_improve
          optimal_act = j;
          optimal_inact = i;
          best_improve = improve;
        endif

      endfor
    endfor

    % Kein verbessernder Austausch mehr
    if best_improve >= 0
        break;
    endif

    % Besten Austausch durchführen
    activate(act_index(optimal_act)) = 0;
    activate(inact_index(optimal_inact)) = 1;

  endfor

endfunction
