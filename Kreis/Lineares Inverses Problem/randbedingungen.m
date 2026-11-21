% Implementierung der Nullränder in A durch Ersetzen der Zeilen und Spalten,
% die zu den Randknoten gehören
% -------------------------------------------------------------------------------------------------

function A = randbedingungen(A,randknoten,n_randknoten)

  for i = 1:n_randknoten
    num = randknoten(i,3);                                                      % Randnummern unter den aktiven Knoten
    A(num,:) = 0; A(:,num) = 0;                                                 % 0 effizienter als zeros(n^2,1), Broadcasting
    A(num,num) = 1;
  endfor

endfunction
