function [combdetectorsFourFolds, combdetectorsThreeFolds, combdetectorsTwoFolds] = channel_combination(D_ext,n)
    %n is the length of the unextended occupation list D
    channels = 1:n;
    combchannelsFourFolds = combinator(length(channels),4,'c');
    combchannelsFourFolds = channels(combchannelsFourFolds);
    combchannelsThreeFolds = combinator(length(channels),3,'c');
    combchannelsThreeFolds = channels(combchannelsThreeFolds);
    combchannelsTwoFolds = combinator(length(channels),2,'c');
    combchannelsTwoFolds = channels(combchannelsTwoFolds);

    index = 1;
    for k = 1:2:size(D_ext,2)
        detectors(index,:) = horzcat(k, k+1);
        index = index + 1;
    end
    
    % Evaluation four-folds combinations 
    index = 1;
    for i = 1:size(combchannelsFourFolds,1)
        for j=detectors(combchannelsFourFolds(i,1),:)
            for k=detectors(combchannelsFourFolds(i,2),:)
                for l=detectors(combchannelsFourFolds(i,3),:)
                    for m=detectors(combchannelsFourFolds(i,4),:)
                        combdetectorsFourFolds(index,:) = [j k l m];
                        index = index + 1;
                    end
                end
            end
        end
    end

    % Evaluation three-folds combinations 
    index = 1;
    for i = 1:size(combchannelsThreeFolds,1)
        for j=detectors(combchannelsThreeFolds(i,1),:)
            for k=detectors(combchannelsThreeFolds(i,2),:)
                for l=detectors(combchannelsThreeFolds(i,3),:)
                    combdetectorsThreeFolds(index,:) = [j k l];
                    index = index + 1;
                end
            end
        end
    end

    % Evaluation two-folds combinations 
    index = 1;
    for i = 1:size(combchannelsTwoFolds,1)
        for j=detectors(combchannelsTwoFolds(i,1),:)
            for k=detectors(combchannelsTwoFolds(i,2),:)
                combdetectorsTwoFolds(index,:) = [j k];
                index = index + 1;
            end
        end
    end

end