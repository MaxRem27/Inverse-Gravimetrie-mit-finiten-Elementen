% Aufbauen der Systemmatrix A und der lokalen Elementmatrix E
% -------------------------------------------------------------------------------------------------

function [A_temp,E] = A_assembly(N)

  % Vorbereitungen
  n = N+1;
  A_temp = sparse(n^2,n^2);

  % lokale Elementmatrix, berechnet auf Referenzquadrat
  E = zeros(4);
  E = 1/6 * [ 4 -1 -2 -1;
             -1  4 -1 -2;
             -2 -1  4 -1;
             -1 -2 -1  4];

  % Assemblieren, Iteration über alle Zellen
  for j = 1:N
    for i = 1:N
      lu = (j-1)*n + i; ru = lu + 1;
      lo = lu + n; ro = lo + 1;
      globale_dofs = [lu ru ro lo];                                             % globale Nummern der Ecken des Elements
      A_temp(globale_dofs, globale_dofs) += E;                                  % Addition von E auf die zugehörigen Ecken
    endfor
  endfor

endfunction
