
url=http://amc-sandbox.ucdenver.edu/User7/bw/

nms=(
    Xrn2_WT_R2_CTD_mnet_220215_
    Xrn2_WT_R3_CTD_mnet_220215_
    Xrn2_WT_R4_CTD_mnet_220215_
    Xrn2_WT_R2_CTD_mnet_220215_5
    Xrn2_WT_R3_CTD_mnet_220215_5
    Xrn2_WT_R4_CTD_mnet_220215_5
)

for nm in ${nms[@]}
do
    fwd=${nm}fw
    rev=${nm}rev

    if [[ ! -s $rev.bedGraph.gz ]]
    then
        bigWigToBedGraph -udcDir=./ $url/$fwd.bw $fwd.bedGraph
        bigWigToBedGraph -udcDir=./ $url/$rev.bw $rev.bedGraph

        gzip $fwd.bedGraph
        gzip $rev.bedGraph
    fi
done

