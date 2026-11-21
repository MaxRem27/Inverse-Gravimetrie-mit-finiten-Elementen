% alle Knoten, die eine aktive Zelle begrenzen, bekommen eine 1
% aktive_knoten beinhaltet x-Position, y-Position und globale Nummer
% randknoten beinhaltet x-Position, y-Position und Nummer des Randknotens unter den aktiven Knoten
% -------------------------------------------------------------------------------------------------

function [aktive_knoten,n_knoten,randknoten,n_randknoten] = find_knoten(aktive_zellen,n_zellen,n)

  % Vorbereitungen
  aktive_knoten = [];
  randknoten = [];
  temp = zeros(n^2,1);
  count_knoten = 0;
  count_randknoten = 0;

  % Iteration über Zellen, einsammeln der zugehörigen Knoten
  for k = 1:n_zellen
    i = aktive_zellen(k,1); j = aktive_zellen(k,2);
    lu = (j-1)*n + i; ru = lu+1; lo = lu+n; ro = lo+1;                          % Gitternummern/ globale Knotennummer
    temp([lu ru ro lo]) += 1;                                                   % zählt, wie oft jeder Knoten genannt wurde = angrenzende Zellen
  endfor

  % Speichern der aktiven Knoten, Iteration über alle Knoten
  for j = 1:n
    for i = 1:n
      num = (j-1)*n + i;                                                        % Gitternummer/ globale Knotennummer

      % Mindestens eine angrenzende Zelle heißt Knoten aktiv
      if temp(num)>0
        count_knoten += 1;
        aktive_knoten(count_knoten,1) = i; aktive_knoten(count_knoten,2) = j;   % Knoten in aktive_knoten aufnehmen
        aktive_knoten(count_knoten,3) = num;                                    % Gitternummer des aktiven Knotens
      endif

      % Weniger als 4 angrenzende Zellen heißt Randknoten
      if (temp(num)>0 && temp(num)<4)
        count_randknoten += 1;
        randknoten(count_randknoten,1) = i; randknoten(count_randknoten,2) = j; % Knoten in randknoten aufnehmen
        randknoten(count_randknoten,3) = count_knoten;                          % Nummer des Randknotens unter aktiven Knoten
      endif

    endfor
  endfor

  % Anzahl der Randknoten und aktiven Knoten übernehmen
  n_knoten = count_knoten;
  n_randknoten = count_randknoten;

endfunction

