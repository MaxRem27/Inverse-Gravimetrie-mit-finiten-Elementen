% Alle Zellen, deren Mittelpunkt innerhalb des Kreises liegt gelten als aktiv
% aktive Zellen beinhaltet x-Position, y-Position und globale Nummer im Quadrat
% -------------------------------------------------------------------------------------------------

function [aktive_zellen, n_zellen] = find_zellen(R,N,h)

  % Vorbereitungen
  aktive_zellen = [];
  count = 0;

  % Iteration über jede Zelle, Entscheidung ob diese im Kreis liegt oder nicht
  for j = 1:N
    y_mitte = -R + (j-1)*h + h/2;                                               % y-Koordinate des Zellmittelpunkts
    for i = 1:N
      x_mitte = -R + (i-1)*h + h/2;                                             % x-Koordinate des Zellmittelpunkts

      % Zelle aktivieren, sofern Mittelpunkt im Kreis liegt
      if sqrt(x_mitte^2+y_mitte^2) <= R
        count += 1;
        num = (j-1)*N + i;                                                      % globale Zellennummer/ Gitternummer
        aktive_zellen(count,:) = [i j num];                                     % x-,y-Wert und globale Nummer
      endif

    endfor
  endfor

  % Anzahl aktiver Zellen
  n_zellen = count;

endfunction

