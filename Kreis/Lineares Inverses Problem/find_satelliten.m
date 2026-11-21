% Berechnung der Knotenindices unter den aktiven Knoten. Breite gibt Anzahl an "inneren Ringen" an
% -------------------------------------------------------------------------------------------------
function satelliten = find_satelliten(aktive_knoten, n_knoten, randknoten, breite)

  % Äußerste Randknoten
  satelliten = randknoten(:,3);

  % Innere Knotenreihen ergänzen
  for l = 1:breite

    % Iteration über alle Knoten
    for k = 1:n_knoten

      % i und j-Wert des aktuellen Knotens
      i = aktive_knoten(k,1); j = aktive_knoten(k,2);

      % Intervalle in x und j-Richtung untersuchen
      knoten_dieser_spalte = find(aktive_knoten(:,1)==i);                       % Knotennummern mit gleicher x-Koordinate
      knoten_dieser_zeile = find(aktive_knoten(:,2)==j);                        % Knotennummern mit gleicher y-Koordinate

      % Größte und kleinste Werte für i und j in der Zeile und Spalte des aktiven Knotens
      i_max = max(aktive_knoten(knoten_dieser_zeile,1));
      i_min = min(aktive_knoten(knoten_dieser_zeile,1));
      j_max = max(aktive_knoten(knoten_dieser_spalte,2));
      j_min = min(aktive_knoten(knoten_dieser_spalte,2));

      % Abstand zum Rand in jede Richtung
      abstand = min([i_max-i, i-i_min, j_max-j, j-j_min]);

      % Nur die Knoten aufnehmen, die den gewünschten Abstand haben
      if abstand == l
        satelliten = [satelliten; k];                                           % k ist die Position in aktive_knoten
      endif

  endfor

  endfor

  satelliten = unique(satelliten);                                              % doppelte rauswerfen

endfunction

