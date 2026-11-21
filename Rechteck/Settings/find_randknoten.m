% Funktion findet alle globalen Nummern der Randknoten
% 1.Spalte: i-Wert, 2.Spalte: j-Wert, 3.Spalte: globale Knotennummer
% -------------------------------------------------------------------------------------------------

function randknoten_temp = find_randknoten(n,anzahl_randknoten)

  % Vorbereitungen
  randknoten_temp = zeros(anzahl_randknoten,3);
  count = 0;

  % Iteration über alle Knoten
  for j = 1:n
    for i = 1:n
      if (i==1) || (i==n) || (j==1) || (j==n)           % alle Randknoten
        count += 1;                                     % bei jedem neuen Randknoten Zähler erhöhen
        num = (j-1)*n + i;                              % globale Knotennummer
        randknoten_temp(count,:) = [i j num];           % x-Schritte, y-Schritte, globale Nummer
      endif
    endfor
  endfor

endfunction
