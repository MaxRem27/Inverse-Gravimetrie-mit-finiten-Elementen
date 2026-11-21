% Implementierung der Nullränder in A durch Ersetzen der Zeilen und Spalten,
% die zu den Randknoten gehören
% -------------------------------------------------------------------------------------------------

function A = randbedingungen(A,randknoten)

  % Vorbereitungen
  anzahl_randknoten = size(randknoten,1);

  % Einbau Randbedingungen für jeden Randknoten
  for i = 1:anzahl_randknoten
    globale_nummer = randknoten(i,3);
    A(globale_nummer,:) = 0; A(:,globale_nummer) = 0;           % 0 effizienter als zeros(n^2,1), Broadcasting
    A(globale_nummer,globale_nummer) = 1;
  endfor

endfunction
