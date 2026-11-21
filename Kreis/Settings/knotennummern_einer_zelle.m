% Zu der Zelle an der Position i,j liefert diese Funktion die Nummern der vier Ecken in der
% Nummerierung unter allen aktiven Knoten
% -------------------------------------------------------------------------------------------------

function [lu ru ro lo] = knotennummern_einer_zelle(i,j,aktive_knoten)

  lu = find(aktive_knoten(:,1)==i & aktive_knoten(:,2)==j); ru = lu+1;          % Nummern der Knoten unter den aktiven
  lo = find(aktive_knoten(:,1)==i & aktive_knoten(:,2)==j+1); ro = lo+1;        % Nummern der Knoten unter den aktiven

endfunction
