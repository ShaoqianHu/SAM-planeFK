# compare with Kausel with SAM for halfspace
#am=1.3
am=1.5

cmp.ps:
	rm -fr seis
	mkdir -p seis;
	cp kausel/0.000.??.v seis/
	cp planeFK_sf0/planeFK/* seis/
	# bandpass the data
	echo "r seis/*; bp c 0.001 0.2 n 4 p 2; w over; quit" | sac
	# change the sign of 22
	echo "r seis/0.000.22.v; mul -1; w over; quit" | sac
	# plot
	# chage header
	sachd dist 0.5 f seis/rt.hk.100.0
	sachd dist 0.5 f seis/0.000.33.v
	sachd dist 1.0 f seis/rt.hk.100.1
	sachd dist 1.0 f seis/0.000.31.v
	sachd dist 1.5 f seis/rt.hk.100.3
	sachd dist 1.5 f seis/0.000.13.v
	sachd dist 2.0 f seis/rt.hk.100.4
	sachd dist 2.0 f seis/0.000.11.v
	sachd dist 2.5 f seis/rt.hk.100.5
	sachd dist 2.5 f seis/0.000.22.v
	# 33
	pssac -R45.5/130/0.2/2.8 -JX8/10 -M${am} -Ekt-3 -W3.0p,red seis/rt.hk.100.? -K -B:"time (s)":a20f5Swne > $@
	pssac -R -J -M${am} -Ekt-3 -W0.4p,black seis/0.000.??.v  -O  -K >> $@
	# label
	echo "50 0.6 25 0 0 CM u@-z@-@+0@+" | pstext -R -J -O -K -Gblack >> $@
	echo "50 1.1 25 0 0 CM u@-r@-@+0@+" | pstext -R -J -O -K -Gblack >> $@
	echo "50 1.6 25 0 0 CM u@-z@-@+1@+" | pstext -R -J -O -K -Gblack >> $@
	echo "50 2.1 25 0 0 CM u@-r@-@+1@+" | pstext -R -J -O -K -Gblack >> $@
	echo "50 2.6 25 0 0 CM u@-@~\161@~@-@+1@+" | pstext -R -J -O -Gblack >> $@
	# to pdf
	ps2raster -A -Tf $@
	rm -f $@
