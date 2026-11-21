% Aufbauen der Rechte Seite
% -------------------------------------------------------------------------------------------------

function [f_temp,g_temp] = f_assembly(N,G,hx,hy,rho,randknoten,dirichlet,E)

  % Vorbereitungen
  n = N+1;
  f_temp = zeros(n^2,1);                                                        % Lastvektor
  g_temp = zeros(n^2,1);                                                        % Werte der Hilfsfunktion g (Homogenisierung)

  % Anteil durch Dichte rho
  b = pi*G*hx*hy * ones(4,1);                                                   % lokaler Beitrag durch Dichte

  % Iteration über jede Zelle, Verteilen der lokalen Last auf die Eckknoten
  for j = 1:N
    for i = 1:N
      num = (j-1)*N + i;                                                        % globale Elementnummer

      if rho(num) > 0
        lu = (j-1)*n + i; ru = lu + 1;
        lo = lu + n; ro = lo + 1;
        globale_dofs = [lu ru ro lo];                                           % globale Nummern der Ecken des Elements
        f_temp(globale_dofs) += rho(num) * b;                                   % oben fehlte noch rho, pro Element konstant
      endif

    endfor
  endfor

  % -----------------------------------------------------------------------------------------------

  % Teil durch Randfunktion g
  g_temp(randknoten(:,3)) = dirichlet;                                          % im Inneren 0, am Rand gleich Randwerte

  % Iteration über alle Zellen
  for j = 1:N
    for i = 1:N

      if (i<=2) || (i>=N-1) || (j<=2) || (j>=N-1)                               % Randknoten "1. & 2. Ordnung" haben Einfluss
        lu = (j-1)*n + i; ru = lu + 1;
        lo = lu + n; ro = lo + 1;
        globale_dofs = [lu ru ro lo];                                           % globale Nummern der Ecken des Elements

        g_lokal = g_temp(globale_dofs);                                         % Raussuchen der Werte von g an den Ecken des Elements

        f_temp(globale_dofs) -= E*g_lokal;                                      % inhomogener Teil in schwacher Form
      endif

    endfor
  endfor

endfunction
