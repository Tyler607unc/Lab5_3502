function J = gps_cost(theta, sats, P, iono)

p = theta(1:3);
p = p(:);
b = theta(4);

geometricRange = sqrt(sum((sats - p.').^2, 2));
delay = iono(sats, p);

predictedRange = geometricRange + b + delay(:);
J = mean((P(:) - predictedRange).^2);
end








  
