% Die Matrix B realisiert das Assemblieren des Dichte-Teils der rechten Seite, dazu
% f_rand_temp speichert die Beiträge des Randterms auf der rechten Seite für jeden Knoten
% -------------------------------------------------------------------------------------------------

function [B_temp, f_rand_temp] = Vorwaertsoperator(N,b,g,E)

  % Vorbereitungen
  n = N+1;
  B_temp = zeros(n^2,N^2);
  f_rand_temp = zeros(n^2,1);

  % Iteration über alle Zellen
  for j = 1:N
    for i = 1:N

      % globale Knotennummern der Eckknoten
      num = (j-1)*N + i;                                                        % globale Elementnummer
      lu = (j-1)*n + i; ru = lu + 1;
      lo = lu + n; ro = lo + 1;
      globale_dofs = [lu ru ro lo];                                             % globale Nummern der Ecken des Elements

      % Teil aus Dichte
      B_temp(globale_dofs,num) = b;                                             % diese Konstruktion erlaubt B*roh=f_dichte für den ersten Anteil

      % Teil aus der Homogenisierung
      if (i<=2) || (i>=N-1) || (j<=2) || (j>=N-1)                               % Randknoten "1. & 2. Ordnung" haben Einfluss

          g_lokal = g(globale_dofs);                                            % Raussuchen der Werte von g an den Ecken des Elements
          f_rand_temp(globale_dofs) += E*g_lokal;                               % Randanteil in schwacher Form

      endif

    endfor
  endfor

endfunction
