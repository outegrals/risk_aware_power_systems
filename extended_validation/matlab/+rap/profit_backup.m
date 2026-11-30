function plan = profit_backup(totalForecast, operatorCount, quantityCaps)
%PROFIT_BACKUP Conditional profit-maximizing deviation and response quantities.
%   Uses consensus aggregate/count. Caps must be supplied from an authorized
%   source; Inf explicitly represents an uncapped prediction. Off-diagonal
%   backup(i,j) assumes deviator j changes while all other nonresponders keep
%   their ERS bids. It is not a simultaneous-response equilibrium or detector.
arguments
    totalForecast (1,1) double {mustBePositive,mustBeFinite}
    operatorCount (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(operatorCount,2)}
    quantityCaps (1,:) double {mustBeNonnegative}
end
assert(numel(quantityCaps)==operatorCount,'One quantity cap is required per operator.');
assert(~any(isnan(quantityCaps)),'Caps cannot contain NaN.');
ers=totalForecast/(2*operatorCount);
assert(all(quantityCaps>=ers),'This prediction assumes the uncapped ERS allocation is feasible.');
predicted=min(quantityCaps,totalForecast*(operatorCount+1)/(4*operatorCount));
backup=nan(operatorCount);
for responder=1:operatorCount
    for deviator=1:operatorCount
        if responder~=deviator
            backup(responder,deviator)=min(quantityCaps(responder), ...
                max(0,(totalForecast-predicted(deviator)-(operatorCount-2)*ers)/2));
        end
    end
end
plan=struct('ersQuantity',ers,'predictedDeviationQuantity',predicted,...
    'backupRowsRespondersColumnsDeviators',backup);
end
