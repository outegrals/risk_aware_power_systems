function [bid, passes] = distributed_cap_allocation(halfForecast, caps)
% Solve the capped equal-share allocation over a synchronous utility star.
% halfForecast is the common aggregate target before caps. Each operator
% compares its own cap with the broadcast share. The utility uses only the
% count and the sum of the newly fixed bids to compute its next broadcast.
% passes counts these share broadcasts, including the final one.
arguments
    halfForecast (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    caps double {mustBeVector,mustBeNonempty,mustBeReal,mustBeFinite,mustBeNonnegative}
end
bid = zeros(size(caps));
open = true(size(caps));
remainingCount = numel(caps);
remainingTarget = halfForecast;
passes = 0;

while remainingCount > 0
    passes = passes + 1;
    share = remainingTarget / remainingCount;
    reachedCap = open & caps < share;
    fixedCount = nnz(reachedCap);
    if fixedCount == 0
        bid(open) = share;
        return
    end

    bid(reachedCap) = caps(reachedCap);
    remainingTarget = max(0, remainingTarget - sum(bid(reachedCap)));
    remainingCount = remainingCount - fixedCount;
    open(reachedCap) = false;
end
% If the full target exceeds available capacity, all bids have reached caps.
end
