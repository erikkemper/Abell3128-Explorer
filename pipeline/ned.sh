cd /home/user/data/ned
for dy in -0.5 -0.25 0 0.25 0.5; do for dx in -0.75 -0.5 -0.25 0 0.25 0.5 0.75; do
ra=$(python3 -c "import math;print(52.5+$dx/math.cos(math.radians(-52.596+$dy)))"); de=$(python3 -c "print(-52.596+$dy)")
f=t_${dx}_${dy}.csv; [ -s $f ] && head -1 $f | grep -q prefname && continue
curl -s -m 90 "https://ned.ipac.caltech.edu/tap/sync" --data-urlencode "REQUEST=doQuery" --data-urlencode "LANG=ADQL" --data-urlencode "FORMAT=csv" --data-urlencode "QUERY=SELECT prefname,ra,dec,z,zunc,zflag,prefphytype,n_dist FROM NEDTAP.objdir WHERE CONTAINS(POINT('J2000',ra,dec),CIRCLE('J2000',$ra,$de,0.18))=1 AND z IS NOT NULL" -o $f
echo "$f $(wc -l < $f) $(head -c 60 $f|head -1)"
done; done
