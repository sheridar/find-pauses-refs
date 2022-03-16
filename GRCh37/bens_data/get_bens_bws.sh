
url=http://amc-sandbox.ucdenver.edu/User7/bw/

nms=(
    Xrn2_WT_R2_CTD_mnet_220215
    Xrn2_WT_R3_CTD_mnet_220215
    Xrn2_WT_R4_CTD_mnet_220215
)

for nm in ${nms[@]}
do
    fwd=${nm}_fw
    rev=${nm}_rev

    bigWigToBedGraph -udcDir=./ $url/$fwd.bw $fwd.bedGraph
    bigWigToBedGraph -udcDir=./ $url/$rev.bw $rev.bedGraph

    gzip $fwd.bedGraph
    gzip $rev.bedGraph
done

