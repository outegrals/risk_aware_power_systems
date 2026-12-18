function results = validate_utility_broadcast(sizes)
% Synchronous star, utility mean broadcast before each operator update.
if nargin==0, sizes=[10 100 1000]; end
results = zeros(numel(sizes),3);
for idx = 1:numel(sizes)
    n = sizes(idx);
    id = (0:n-1)';
    forecast = 80 + 0.4*mod(id,100);
    public = forecast + 10*sin(id+1);
    private = 2*forecast-public;
    target = mean(forecast);
    count = 1;
    reference = 1/(n+1);
    initialError = norm([public;private]-target);
    relativeError = 1;
    rounds = 0;
    while relativeError > 1e-6 && rounds < 1000
        old = public;
        public = old + 0.25*(mean(old)-old+private-old);
        private = private + 0.25*(old-private);
        count = count + 0.25*(reference-count);
        rounds = rounds+1;
        relativeError = max(norm([public;private]-target)/initialError,abs(count-reference)/(1-reference));
    end
    assert(relativeError<=1e-6);
    assert(abs(sum(public+private)-2*sum(forecast))<1e-7);
    results(idx,:) = [n rounds relativeError];
end
end
