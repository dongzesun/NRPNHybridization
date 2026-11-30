"""Generated even-graded local SH radiative source jets for the tree-action diagnostic."""
import math

def M2_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = nu*potential
    v_1 = nu*speed_squared
    v_2 = potential**2
    v_3 = speed_squared**2
    v_4 = potential*v_1
    v_5 = nu*v_2
    v_6 = nu*v_3
    v_7 = radial_speed**2
    v_8 = potential*v_7
    v_9 = nu**2
    v_10 = potential*speed_squared
    v_11 = v_10*v_9
    v_12 = v_8*v_9
    v_13 = potential*radial_speed
    v_14 = radial_speed*speed_squared
    v_15 = (25/63)*v_7
    v_16 = potential*v_9
    v_17 = speed_squared*v_9
    v_18 = potential**3
    v_19 = speed_squared**3
    v_20 = (428/105)*log_infrared
    v_21 = radial_speed**4
    v_22 = nu**3
    v_23 = v_2*v_7
    v_24 = v_2*v_9
    v_25 = radial_speed*v_10
    v_26 = radial_speed**3
    v_27 = v_3*v_9
    v_28 = speed_squared*v_7
    return (
        (1, 0, 0),
        (-5/7*potential + (29/42)*speed_squared + (8/7)*v_0 - 29/14*v_1, (12/7)*nu*radial_speed - 4/7*radial_speed, 11/21 - 11/7*nu),
        ((907/756)*nu*potential*v_7 + (2021/756)*potential*speed_squared - 4883/756*v_11 - 1273/756*v_12 + (337/252)*v_2*v_9 - 355/252*v_2 + (3545/504)*v_3*v_9 + (253/504)*v_3 - 5947/756*v_4 - 953/126*v_5 - 1835/504*v_6 - 131/756*v_8, (4057/378)*radial_speed*v_0 + (202/63)*radial_speed*v_1 + (209/54)*v_13*v_9 - 155/54*v_13 - 418/63*v_14*v_9 - 26/63*v_14, -nu*v_15 + (106/27)*potential + (41/126)*speed_squared - 335/189*v_0 - 337/126*v_1 + v_15*v_9 - 985/189*v_16 + (733/126)*v_17 + (5/63)*v_7),
        (-44/3*log_one*nu*v_18 + (5545/8316)*nu*potential*speed_squared*v_7 + (15502/385)*nu*v_18 - 7993/1584*nu*v_19 + (52153/4158)*nu*v_2*v_7 + (153407/8316)*potential*speed_squared*v_22*v_7 - 311/99*potential*v_21*v_22 + (16319/5544)*potential*v_21*v_9 + (2/99)*potential*v_21 + (299857/8316)*potential*v_22*v_3 + (218411/8316)*potential*v_3*v_9 + (307/77)*potential*v_3 - 37369/2772*speed_squared*v_2*v_22 + (434909/16632)*speed_squared*v_2*v_9 + (187183/83160)*speed_squared*v_2 - 757/5544*speed_squared*v_8 - 1745/2772*v_0*v_21 - 94475/4158*v_0*v_3 - 605419/16632*v_1*v_2 - 98311/16632*v_17*v_8 - v_18*v_20 + (13289/8316)*v_18*v_22 - 3632/693*v_18*v_9 + (6285233/207900)*v_18 - 328663/11088*v_19*v_22 + (117067/5544)*v_19*v_9 + (4561/11088)*v_19 - 54121/5544*v_22*v_23 - 8539/20790*v_23 - 4652/231*v_24*v_7, (237893/8316)*nu*potential*radial_speed*speed_squared + (3233/2772)*nu*potential*v_26 + (406333/8316)*nu*radial_speed*v_2 + (6103/1386)*nu*radial_speed*v_3 - 895/77*potential*v_22*v_26 + (305/2772)*potential*v_26 - 188063/4158*radial_speed*v_11 + (4441/1386)*radial_speed*v_2*v_22 - 12587/20790*radial_speed*v_2 + (40687/1386)*radial_speed*v_22*v_3 - 2713/198*radial_speed*v_24 - 13693/693*radial_speed*v_27 - 457/1386*radial_speed*v_3 - 8611/2772*v_16*v_26 - 58565/2079*v_22*v_25 - 2839/693*v_25, -5807/1386*v_0*v_7 - 1135/1386*v_1*v_7 + (129781/4158)*v_10*v_22 + (587/154)*v_10 + (25660/2079)*v_11 + (515/1386)*v_12 + (1795/693)*v_17*v_7 + v_2*v_20 - 24314/2079*v_2*v_22 - 40716/1925*v_2 - 3445/1386*v_22*v_28 - 139999/5544*v_22*v_3 + (8245/693)*v_22*v_8 + (62576/2079)*v_24 + (45421/2772)*v_27 + (115/1386)*v_28 + (1369/5544)*v_3 - 67933/4158*v_4 - 10762/2079*v_5 - 19351/5544*v_6 + (79/77)*v_8),
    )

def M2_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*radial_speed
    v_1 = nu*v_0
    v_2 = nu*potential
    v_3 = nu*speed_squared
    v_4 = nu*radial_speed
    v_5 = speed_squared*v_0
    v_6 = radial_speed**3
    v_7 = potential*v_6
    v_8 = potential**2
    v_9 = radial_speed*v_8
    v_10 = v_0*v_3
    v_11 = v_2*v_6
    v_12 = v_4*v_8
    v_13 = nu**2
    v_14 = v_13*v_5
    v_15 = v_13*v_7
    v_16 = v_13*v_9
    v_17 = speed_squared**2
    v_18 = nu*v_8
    v_19 = nu*v_17
    v_20 = radial_speed**2
    v_21 = potential*v_20
    v_22 = v_13*v_21
    v_23 = radial_speed*speed_squared
    v_24 = radial_speed**5
    v_25 = potential*v_24
    v_26 = potential**3
    v_27 = radial_speed*v_26
    v_28 = v_26*v_4
    v_29 = v_0*v_17
    v_30 = speed_squared*v_7
    v_31 = speed_squared*v_9
    v_32 = v_6*v_8
    v_33 = nu**3
    v_34 = v_13*v_17
    v_35 = v_13*v_8
    v_36 = speed_squared**3
    v_37 = radial_speed**4
    v_38 = potential*v_37
    v_39 = speed_squared*v_8
    v_40 = v_20*v_8
    v_41 = radial_speed*v_17
    return (
        (0, 2, 0),
        (-2/21*v_0 + (9/7)*v_1, -40/21*potential + (17/21)*speed_squared + (26/7)*v_2 - 17/7*v_3, (10/21)*radial_speed - 10/7*v_4),
        ((577/252)*v_10 - 601/252*v_11 + (3641/378)*v_12 - 715/252*v_14 + (355/252)*v_15 + (923/189)*v_16 + (25/252)*v_5 + (131/252)*v_7 + (106/27)*v_9, (58/21)*nu*potential*v_20 - 205/21*potential*speed_squared*v_13 + (37/21)*potential*speed_squared - 20/7*potential*v_3 + (1873/252)*v_13*v_17 + (172/27)*v_13*v_8 + (149/252)*v_17 - 10235/378*v_18 - 1027/252*v_19 - 29/21*v_21 - 79/21*v_22 - 1114/189*v_8, -185/63*radial_speed*v_3 - 943/126*v_0*v_13 + (559/126)*v_0 + (55/126)*v_1 + (365/63)*v_13*v_23 + (25/63)*v_23),
        ((428/35)*log_infrared*v_27 + 44*log_one*v_28 + (2953/264)*speed_squared*v_15 - 31774/2079*speed_squared*v_16 + (11965/5544)*v_0*v_19 - 7919/924*v_0*v_34 - 31105/5544*v_13*v_25 + (31940/2079)*v_13*v_27 - 44255/2079*v_18*v_6 + (9035/5544)*v_2*v_24 + (11345/5544)*v_25*v_33 - 10/99*v_25 + (28393/2079)*v_27*v_33 - 1673842/17325*v_27 - 822689/5940*v_28 + (19513/1848)*v_29*v_33 + (211/5544)*v_29 - 155/33*v_3*v_7 + (50768/2079)*v_3*v_9 - 11999/1386*v_30*v_33 + (2719/5544)*v_30 - 149753/8316*v_31*v_33 + (41401/6930)*v_31 + (79819/8316)*v_32*v_33 + (20353/10395)*v_32 + (20311/8316)*v_35*v_6, -1712/105*log_infrared*v_26 - 88/3*log_one*nu*v_26 + (3578/693)*nu*potential*speed_squared*v_20 + (15805/594)*nu*v_20*v_8 + (3460937/41580)*nu*v_26 - 10513/1848*nu*v_36 + (21607/693)*potential*speed_squared*v_20*v_33 + (2641/1386)*potential*v_13*v_17 + (2141/126)*potential*v_13*v_37 + (123023/2772)*potential*v_17*v_33 + (3211/924)*potential*v_17 + (137507/2772)*speed_squared*v_13*v_8 - 97/154*speed_squared*v_21 - 601/22*speed_squared*v_22 - 78467/2079*v_13*v_26 + (20765/924)*v_13*v_36 - 9881/693*v_17*v_2 - 95/63*v_2*v_37 - 112615/2079*v_20*v_35 + (3052/297)*v_26*v_33 + (883664/7425)*v_26 - 14477/308*v_3*v_8 - 18435/616*v_33*v_36 - 2129/252*v_33*v_38 - 15145/594*v_33*v_39 - 52708/2079*v_33*v_40 + (911/1848)*v_36 - 73/252*v_38 - 152161/41580*v_39 - 673213/41580*v_40, (8405/462)*radial_speed*v_34 - 13247/924*v_10 - 1075/308*v_11 + (182041/8316)*v_12 - 5359/1386*v_14 + (7349/2772)*v_15 + (99515/4158)*v_16 - 3895/924*v_17*v_4 - 8045/308*v_33*v_41 + (4228/99)*v_33*v_5 + (8797/1386)*v_33*v_7 - 102871/4158*v_33*v_9 + (305/924)*v_41 + (496/99)*v_5 + (521/2772)*v_7 + (547727/20790)*v_9),
    )

def M2_5(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*speed_squared
    v_1 = radial_speed*v_0
    v_2 = radial_speed**3
    v_3 = potential*v_2
    v_4 = potential**2
    v_5 = radial_speed**2
    v_6 = 240*potential
    v_7 = potential*radial_speed
    v_8 = radial_speed**5
    v_9 = potential*v_8
    v_10 = potential**3
    v_11 = radial_speed*v_10
    v_12 = speed_squared**2
    v_13 = v_12*v_7
    v_14 = v_2*v_4
    v_15 = nu*v_13
    v_16 = speed_squared*v_3
    v_17 = nu*v_16
    v_18 = speed_squared*v_4
    v_19 = radial_speed*v_18
    v_20 = nu*v_19
    v_21 = nu*v_10
    v_22 = radial_speed**4
    v_23 = potential*v_22
    v_24 = nu*v_22
    v_25 = 60*nu
    v_26 = v_4*v_5
    v_27 = nu*v_26
    v_28 = radial_speed*v_4
    v_29 = nu*v_28
    v_30 = radial_speed**7
    v_31 = potential*v_30
    v_32 = potential**4
    v_33 = radial_speed*v_32
    v_34 = nu*v_33
    v_35 = speed_squared**3
    v_36 = v_35*v_7
    v_37 = v_0*v_8
    v_38 = speed_squared*v_11
    v_39 = v_4*v_8
    v_40 = v_10*v_2
    v_41 = nu*v_36
    v_42 = nu*v_37
    v_43 = nu*v_11
    v_44 = speed_squared*v_43
    v_45 = nu*v_39
    v_46 = v_2*v_21
    v_47 = nu**2
    v_48 = v_31*v_47
    v_49 = v_33*v_47
    v_50 = v_12*v_3
    v_51 = v_12*v_28
    v_52 = speed_squared*v_14
    v_53 = nu*v_14
    v_54 = speed_squared*v_53
    v_55 = v_38*v_47
    v_56 = v_39*v_47
    v_57 = v_40*v_47
    v_58 = v_47*v_50
    v_59 = v_47*v_51
    v_60 = radial_speed**6
    v_61 = potential*v_35
    v_62 = v_32*v_47
    v_63 = v_12*v_4
    v_64 = v_10*v_5
    v_65 = v_47*v_61
    v_66 = v_47*v_64
    v_67 = v_47*v_9
    v_68 = radial_speed**9
    v_69 = potential*v_68
    v_70 = potential**5
    v_71 = radial_speed*v_70
    v_72 = nu*v_71
    v_73 = speed_squared**4
    v_74 = v_7*v_73
    v_75 = v_30*v_4
    v_76 = v_10*v_8
    v_77 = speed_squared*v_33
    v_78 = nu*v_32
    v_79 = nu**3
    v_80 = v_12*v_9
    v_81 = v_11*v_12
    v_82 = speed_squared*v_34
    v_83 = math.pi**2
    v_84 = v_3*v_35
    v_85 = v_12*v_14
    v_86 = (193725/16)*v_83
    v_87 = radial_speed**8
    v_88 = potential*v_87
    v_89 = speed_squared*v_32
    v_90 = nu*v_70
    v_91 = v_0*v_60
    v_92 = v_4*v_60
    v_93 = v_35*v_4
    v_94 = v_10*v_12
    v_95 = v_32*v_5
    v_96 = v_5*v_61
    v_97 = speed_squared*v_64
    v_98 = v_5*v_78
    v_99 = v_18*v_22
    return (
        (-90*v_1 + 210*v_3, 48*potential*speed_squared - 16*v_4 - v_5*v_6, 60*v_7),
        (270*nu*potential*v_8 + (408/7)*nu*radial_speed*v_10 + 870*nu*v_2*v_4 + 395*potential*speed_squared*v_2 + (6716/7)*radial_speed*speed_squared*v_4 - 5924/21*v_11 - 1035/7*v_13 - 2536*v_14 - 360/7*v_15 - 30*v_17 - 1794/7*v_20 - 90*v_9, (228/7)*nu*potential*v_12 + (348/7)*nu*speed_squared*v_4 + 240*potential*speed_squared*v_5 + (78/7)*potential*v_12 - v_0*v_25*v_5 + (6368/21)*v_10 - 7978/21*v_18 - 320/7*v_21 - 690*v_23 - v_24*v_6 - 912*v_27 + 2206*v_4*v_5, -radial_speed*speed_squared*v_6 + v_1*v_25 - 620/3*v_28 + 140*v_29 + 550*v_3),
        (-5665*nu*v_31 - 3985*nu*v_50 + (5633/7)*v_12*v_29 + (7205/4)*v_31 + (556432/189)*v_33 - 203048/189*v_34 + (10520/21)*v_36*v_47 - 590/3*v_36 + 4890*v_37*v_47 - 11415/4*v_37 - 361859/63*v_38 + (153050/21)*v_39 + (42986/3)*v_40 + (9265/21)*v_41 + 8925*v_42 + (74603/126)*v_44 - 205435/21*v_45 - 397589/42*v_46 + (16985/21)*v_47*v_52 - 2915*v_48 + (30512/189)*v_49 + (2815/2)*v_50 + (16718/7)*v_51 - 218138/21*v_52 + (68506/21)*v_54 - 4432/9*v_55 + (4255/3)*v_56 + (62833/21)*v_57 - 2855*v_58 - 3814/7*v_59, (31470/7)*nu*potential*v_12*v_5 + 8350*nu*potential*v_60 + (22594/63)*nu*speed_squared*v_10 + (469676/63)*nu*v_10*v_5 + (184813/21)*nu*v_22*v_4 + (3452/189)*nu*v_32 - 5650/21*nu*v_61 - 142/21*nu*v_63 + 3460*potential*speed_squared*v_22 + (19140/7)*potential*v_12*v_47*v_5 - 9045/7*potential*v_12*v_5 + (1814/21)*potential*v_35 + 4100*potential*v_47*v_60 - 2615*potential*v_60 - 1084/9*speed_squared*v_10*v_47 + (112726/63)*speed_squared*v_10 - 2158*speed_squared*v_26*v_47 - 23269/7*speed_squared*v_27 + (27163/7)*speed_squared*v_4*v_5 - 6000*v_0*v_22*v_47 - 11990*v_0*v_24 + (8584/21)*v_12*v_4*v_47 + (14/3)*v_22*v_4*v_47 - 11825/21*v_22*v_4 - 371890/189*v_32 - 11420/189*v_62 - 12332/21*v_63 - 548878/63*v_64 - 4784/21*v_65 - 164768/63*v_66, -1480*nu*v_9 + (2672/63)*v_11*v_47 - 21566/63*v_11 - 4650/7*v_13*v_47 + (855/7)*v_13 - 3170/3*v_14*v_47 - 7690/3*v_14 - 2070/7*v_15 + 2000*v_16*v_47 - 650*v_16 + 1450*v_17 + (20408/21)*v_19*v_47 + (11636/21)*v_19 - 10160/21*v_20 + (9655/63)*v_43 + (3230/3)*v_53 - 1530*v_67 + (1495/2)*v_9),
        (6420*log_infrared*radial_speed*v_10*v_12 - 38520*log_infrared*speed_squared*v_40 + 42372*log_infrared*v_10*v_8 + 10272*log_infrared*v_2*v_32 - 1712/5*log_infrared*v_71 - 20544/5*log_infrared*v_77 + 6160*log_one*nu*v_2*v_32 - 352*log_one*v_72 - 1584*log_one*v_82 + (242465/462)*nu*potential*radial_speed*v_73 + (85785/4)*nu*potential*v_12*v_8 + (36205/4)*nu*potential*v_68 + (1037521609/20790)*nu*radial_speed*speed_squared*v_32 + (64575/32)*nu*radial_speed*v_10*v_12*v_83 + (6273/8)*nu*radial_speed*v_70*v_83 + (2670011/21)*nu*speed_squared*v_10*v_2 - 100385/4*nu*v_0*v_30 + (426195/32)*nu*v_10*v_8*v_83 + (3447203/42)*nu*v_12*v_2*v_4 - 3677230/21*nu*v_18*v_8 + (122385/16)*nu*v_2*v_32*v_83 + (195275/2)*nu*v_30*v_4 - 77785/12*nu*v_84 + (707195/462)*potential*radial_speed*v_47*v_73 + (82565/2)*potential*speed_squared*v_30*v_47 + 32255*potential*speed_squared*v_30*v_79 + (28155/8)*potential*speed_squared*v_30 + (44675/3)*potential*v_2*v_35*v_79 + (9695/6)*potential*v_2*v_35 + (1070078242/17325)*radial_speed*speed_squared*v_32 + (19684013/1386)*radial_speed*v_10*v_12*v_47 + (154454/33)*radial_speed*v_35*v_4*v_79 + (25094/11)*radial_speed*v_35*v_4 + (809090/2079)*radial_speed*v_70*v_79 + (61240/7)*speed_squared*v_10*v_2*v_79 + (39441043/105)*speed_squared*v_10*v_2 + (2342225/84)*speed_squared*v_4*v_47*v_8 + (4591075/84)*speed_squared*v_4*v_79*v_8 + (278777/14)*speed_squared*v_4*v_8 - speed_squared*v_46*v_86 - 9337124/2079*speed_squared*v_49 - 601943/42*speed_squared*v_57 + (84058/21)*v_10*v_79*v_8 + (52747/3)*v_12*v_2*v_4*v_47 - 75428603/2772*v_12*v_43 - 33975/2*v_12*v_67 + (1699199/189)*v_2*v_32*v_79 - 143375842/945*v_2*v_32 - 5541565/189*v_2*v_62 - 34454879/378*v_2*v_78 - 10341145/84*v_21*v_8 - 3816061/462*v_28*v_35*v_47 - 3908929/462*v_29*v_35 - 44785/2*v_47*v_69 - 2951336/2079*v_47*v_71 - 1050795/28*v_47*v_75 - 755239/14*v_47*v_76 - 9745/3*v_47*v_84 - 19435/2*v_69*v_79 - 910*v_69 - 11982794/825*v_71 - 79303684/10395*v_72 - 991625/462*v_74*v_79 - 15360/77*v_74 - 137295/4*v_75*v_79 - 55067/7*v_75 - 14048143/35*v_76 - 822352/2079*v_77*v_79 - 34035*v_79*v_80 - 2461868/693*v_79*v_81 - 629521/21*v_79*v_85 - 31275/8*v_80 - 222241643/3465*v_81 - 43173/16*v_82*v_83 - 98272/7*v_85, 30816*log_infrared*speed_squared*v_10*v_5 + (80464/35)*log_infrared*speed_squared*v_32 - 46224*log_infrared*v_10*v_22 - 37664/105*log_infrared*v_70 - 15408/7*log_infrared*v_94 - 13696*log_infrared*v_95 + 352*log_one*nu*speed_squared*v_32 - 1408/3*log_one*v_90 - 7568*log_one*v_98 + (85145/2)*nu*potential*speed_squared*v_60 + (415175/42)*nu*potential*v_35*v_5 - 230779/462*nu*potential*v_73 + (64575/8)*nu*speed_squared*v_10*v_5*v_83 + (10705453/84)*nu*speed_squared*v_22*v_4 + (15375/16)*nu*speed_squared*v_32*v_83 + (5571536/693)*nu*v_10*v_12 + (7535453/42)*nu*v_10*v_22 - 70995/2*nu*v_12*v_23 + (206178853/1890)*nu*v_32*v_5 + (172559/66)*nu*v_35*v_4 + (131465848/10395)*nu*v_70 - 15250*nu*v_88 - 1979865/28*nu*v_92 + 114345*potential*v_12*v_22*v_47 + 36150*potential*v_12*v_22*v_79 + (6215/4)*potential*v_12*v_22 + (215104/231)*potential*v_47*v_73 + 73400*potential*v_47*v_87 + (68895/77)*potential*v_73*v_79 + (12184/231)*potential*v_73 + 11975*potential*v_79*v_87 - 13669303/126*speed_squared*v_21*v_5 + (357743/28)*speed_squared*v_22*v_4 + (7149529/2079)*speed_squared*v_32*v_47 - 137162/63*speed_squared*v_66 - 460028777/20790*speed_squared*v_78 + (1456172/693)*v_10*v_12*v_79 + (13362424/693)*v_10*v_12 + (370492/7)*v_10*v_22*v_47 + (159200/21)*v_10*v_22*v_79 + (13707558/35)*v_10*v_22 - 9225/16*v_12*v_21*v_83 - 15097/7*v_12*v_26 - 709043/14*v_12*v_27 + (276632/7)*v_12*v_4*v_47*v_5 + (194807/7)*v_12*v_4*v_5*v_79 - v_21*v_22*v_86 + (2302834/189)*v_32*v_47*v_5 + (27398204/189)*v_32*v_5 + (2975275/28)*v_4*v_47*v_60 + 48405*v_4*v_60*v_79 - 1704484/2079*v_47*v_70 - 163355*v_47*v_91 - 57432/77*v_47*v_93 - 2276962/693*v_47*v_94 - 1703195/12*v_47*v_99 - 543650/21*v_5*v_65 - 18764/693*v_70*v_79 + (602736056/51975)*v_70 - 565690/693*v_79*v_89 - 38370*v_79*v_91 - 482761/231*v_79*v_93 - 162854/27*v_79*v_95 - 265550/21*v_79*v_96 - 975854/63*v_79*v_97 - 2799455/42*v_79*v_99 - 2993/8*v_83*v_90 - 95325/16*v_83*v_98 - 1775/4*v_88 - 1324896758/51975*v_89 - 740*v_91 - 45587/4*v_92 - 7954/231*v_93 - 14410/21*v_96 - 83952914/315*v_97, 3424*log_infrared*radial_speed*v_32 + 11984*log_infrared*v_10*v_2 - 5136*log_infrared*v_38 + 1760*log_one*nu*radial_speed*v_32 + 5575*nu*potential*v_12*v_2 + 3700*nu*potential*v_30 + (1104413/42)*nu*radial_speed*speed_squared*v_10 + (38294/21)*nu*radial_speed*v_12*v_4 + (7995/8)*nu*radial_speed*v_32*v_83 + (21525/8)*nu*v_10*v_2*v_83 + (79970/21)*potential*radial_speed*v_35*v_47 + (59540/21)*potential*radial_speed*v_35*v_79 + 52065*potential*speed_squared*v_47*v_8 + 12720*potential*speed_squared*v_79*v_8 + (425/2)*potential*v_12*v_2 + (1865/4)*potential*v_30 + (39720/7)*radial_speed*speed_squared*v_10*v_79 + (1336064/35)*radial_speed*speed_squared*v_10 + (16460/7)*radial_speed*v_12*v_4 + (733562/189)*radial_speed*v_32*v_47 + (592268/21)*speed_squared*v_2*v_4*v_47 + (481378/21)*speed_squared*v_2*v_4*v_79 + (533636/63)*v_10*v_2*v_47 - 4070*v_31*v_79 - 24460/27*v_33*v_79 - 23929924/945*v_33 - 5470126/189*v_34 - 710/21*v_36 - 485*v_37 - 37155/2*v_39*v_79 + (88029/10)*v_4*v_8 - 605134/63*v_40*v_79 - 4027486/45*v_40 - 35285/42*v_41 - 18285/2*v_42 - 9225/8*v_44*v_83 - 8365/2*v_45 - 9523607/126*v_46 - 26975*v_48 - 10850*v_50*v_79 - 139264/21*v_51*v_79 - 10546*v_52 - 56050/21*v_54 - 3357*v_55 - 24685*v_56 - 28425*v_58 - 131825/21*v_59),
    )

def M2_6(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**3
    v_1 = radial_speed**4
    v_2 = potential*v_1
    v_3 = speed_squared**2
    v_4 = potential*v_3
    v_5 = potential**2
    v_6 = speed_squared*v_5
    v_7 = radial_speed**2
    v_8 = potential*v_7
    v_9 = speed_squared*v_8
    v_10 = v_5*v_7
    v_11 = potential*speed_squared
    v_12 = radial_speed**3
    v_13 = potential*v_12
    v_14 = radial_speed*v_5
    v_15 = potential**4
    v_16 = nu*v_15
    v_17 = radial_speed**6
    v_18 = speed_squared**3
    v_19 = potential*v_18
    v_20 = speed_squared*v_0
    v_21 = potential*v_17
    v_22 = nu*v_21
    v_23 = nu*v_19
    v_24 = speed_squared*v_2
    v_25 = v_1*v_5
    v_26 = nu*v_25
    v_27 = v_3*v_5
    v_28 = nu*v_27
    v_29 = v_0*v_7
    v_30 = nu*v_29
    v_31 = speed_squared*v_10
    v_32 = radial_speed**5
    v_33 = potential*v_32
    v_34 = radial_speed*v_0
    v_35 = nu*v_34
    v_36 = radial_speed*v_4
    v_37 = speed_squared*v_13
    v_38 = radial_speed*v_6
    v_39 = v_12*v_5
    v_40 = nu*v_0
    v_41 = nu*v_2
    v_42 = nu*v_6
    v_43 = nu*v_10
    v_44 = potential**5
    v_45 = radial_speed**8
    v_46 = potential*v_45
    v_47 = speed_squared**4
    v_48 = potential*v_47
    v_49 = speed_squared*v_16
    v_50 = nu**2
    v_51 = v_44*v_50
    v_52 = v_17*v_5
    v_53 = v_0*v_1
    v_54 = v_0*v_3
    v_55 = v_15*v_7
    v_56 = v_11*v_17
    v_57 = nu*v_56
    v_58 = v_3*v_40
    v_59 = v_2*v_3
    v_60 = v_18*v_8
    v_61 = nu*v_60
    v_62 = v_1*v_42
    v_63 = speed_squared*v_30
    v_64 = v_50*v_56
    v_65 = v_50*v_52
    v_66 = v_18*v_5
    v_67 = v_50*v_66
    v_68 = v_50*v_53
    v_69 = v_50*v_55
    v_70 = v_10*v_3
    v_71 = v_50*v_60
    v_72 = v_1*v_6
    v_73 = v_50*v_72
    v_74 = radial_speed**7
    v_75 = potential*v_74
    v_76 = radial_speed*v_15
    v_77 = radial_speed*v_19
    v_78 = v_11*v_32
    v_79 = radial_speed*v_20
    v_80 = v_32*v_5
    v_81 = v_0*v_12
    v_82 = nu*v_20
    v_83 = v_12*v_4
    v_84 = v_14*v_3
    v_85 = v_12*v_6
    v_86 = nu*v_4
    v_87 = v_15*v_50
    v_88 = v_20*v_50
    v_89 = v_4*v_7
    v_90 = v_25*v_50
    v_91 = v_27*v_50
    v_92 = v_29*v_50
    v_93 = potential**6
    v_94 = nu*v_93
    v_95 = potential*radial_speed**10
    v_96 = potential*speed_squared**5
    v_97 = speed_squared*v_44
    v_98 = nu*v_44
    v_99 = speed_squared*v_98
    v_100 = v_11*v_45
    v_101 = nu**3
    v_102 = v_45*v_5
    v_103 = v_47*v_5
    v_104 = v_0*v_17
    v_105 = v_0*v_18
    v_106 = v_1*v_15
    v_107 = v_15*v_3
    v_108 = v_44*v_7
    v_109 = math.pi**2
    v_110 = v_17*v_40
    v_111 = v_18*v_40
    v_112 = v_1*v_16
    v_113 = v_16*v_3
    v_114 = v_7*v_98
    v_115 = v_47*v_8
    v_116 = v_18*v_2
    v_117 = v_17*v_4
    v_118 = v_17*v_6
    v_119 = v_1*v_20
    v_120 = speed_squared*v_55
    v_121 = v_1*v_82
    v_122 = v_49*v_7
    v_123 = v_10*v_18
    v_124 = v_25*v_3
    v_125 = v_29*v_3
    v_126 = v_3*v_30
    v_127 = potential*radial_speed**9
    v_128 = radial_speed*v_44
    v_129 = radial_speed*v_98
    v_130 = radial_speed*v_48
    v_131 = v_11*v_74
    v_132 = speed_squared*v_15
    v_133 = radial_speed*v_132
    v_134 = v_5*v_74
    v_135 = v_0*v_32
    v_136 = v_12*v_15
    v_137 = nu*v_48
    v_138 = radial_speed*v_49
    v_139 = v_32*v_40
    v_140 = v_12*v_16
    v_141 = v_13*v_18
    v_142 = v_32*v_4
    v_143 = v_14*v_18
    v_144 = v_32*v_6
    v_145 = v_3*v_34
    v_146 = v_12*v_20
    v_147 = v_3*v_35
    v_148 = v_12*v_82
    v_149 = v_48*v_50
    v_150 = v_132*v_50
    v_151 = v_12*v_27
    v_152 = (193725/8)*v_109
    v_153 = v_1*v_40
    v_154 = v_16*v_7
    v_155 = speed_squared*v_29
    return (
        (16*v_0 - 210*v_10 - 1890*v_2 - 90*v_4 + 42*v_6 + 1260*v_9, -900*radial_speed*v_11 + 2100*v_13 + 360*v_14, 108*potential*speed_squared - 76*v_5 - 540*v_8),
        (1620*nu*potential*speed_squared*v_1 + 270*nu*potential*v_3*v_7 + (1602/7)*nu*speed_squared*v_0 + 4863*nu*speed_squared*v_5*v_7 + 990*potential*v_17 + 2220*potential*v_3*v_7 + 6862*v_0*v_7 + 28230*v_1*v_5 - 596/7*v_15 - 312/7*v_16 - 1035/7*v_19 - 21286/21*v_20 - 2970*v_22 - 360/7*v_23 - 4005*v_24 - 10695*v_26 - 780/7*v_28 + (7967/7)*v_3*v_5 - 1314*v_30 - 17407*v_31, 2700*nu*v_33 - 2700/7*nu*v_36 - 600*nu*v_37 - 15828/7*nu*v_38 + 11160*nu*v_39 + 6030*v_33 - 49320/7*v_34 + (9696/7)*v_35 + (900/7)*v_36 - 3650*v_37 + (65840/7)*v_38 - 24420*v_39, (648/7)*nu*potential*v_3 - 360*nu*v_9 + 3090*potential*speed_squared*v_7 + (15748/21)*v_0 - 4540*v_2 - 1602/7*v_4 - 460/7*v_40 - 240*v_41 - 352/7*v_42 - 2142*v_43 + 2996*v_5*v_7 - 2846/7*v_6),
        (80490*nu*potential*v_1*v_3 + 73645*nu*potential*v_45 + (9265/21)*nu*potential*v_47 + (924089/6)*nu*v_0*v_1 + (4562483/189)*nu*v_15*v_7 + (3734995/28)*nu*v_17*v_5 + (8313/7)*nu*v_18*v_5 + (47837/14)*nu*v_3*v_5*v_7 + (94288/63)*nu*v_44 + 44000*potential*speed_squared*v_17 + 50145*potential*v_1*v_3*v_50 + (33595/6)*potential*v_18*v_7 + 37895*potential*v_45*v_50 + (10520/21)*potential*v_47*v_50 + (90659/7)*speed_squared*v_0*v_50*v_7 + (918370/7)*speed_squared*v_0*v_7 + (4304845/28)*speed_squared*v_1*v_5 + (67184/189)*speed_squared*v_15*v_50 + (1809397/189)*speed_squared*v_15 + (15476/63)*v_0*v_3*v_50 + (18447/7)*v_18*v_5 + (82008/7)*v_3*v_5*v_50*v_7 - 47114/63*v_44 - 93665/4*v_46 - 590/3*v_48 - 181211/189*v_49 - 4780/63*v_51 - 2619215/28*v_52 - 616169/3*v_53 - 78041/9*v_54 - 13080664/189*v_55 - 137830*v_57 - 41611/18*v_58 - 107745/4*v_59 - 45130/3*v_61 - 2647845/28*v_62 - 252600/7*v_63 - 74195*v_64 - 49315/4*v_65 - 6506/7*v_67 - 135475/3*v_68 - 897587/189*v_69 - 781339/14*v_70 - 36215/3*v_71 - 43345/4*v_73, -103180*nu*v_75 + 175860*nu*v_78 - 886665/7*nu*v_80 - 9636*nu*v_84 - 2315024/189*radial_speed*v_16 + (235600/21)*radial_speed*v_23 + (734159/63)*radial_speed*v_82 - 2824639/21*v_12*v_40 + 89248*v_12*v_42 - 87400*v_12*v_86 - 50930*v_50*v_75 + (653816/189)*v_50*v_76 + (159800/21)*v_50*v_77 + 88380*v_50*v_78 - 26408/63*v_50*v_79 - 5295*v_50*v_80 + (829042/21)*v_50*v_81 - 48850*v_50*v_83 - 12116*v_50*v_84 + (221974/7)*v_50*v_85 + (64735/2)*v_75 + (9967228/189)*v_76 - 71600/21*v_77 - 105075/2*v_78 - 3519490/63*v_79 + (95775/7)*v_80 + (388052/3)*v_81 + 25700*v_83 + (126426/7)*v_84 - 388236/7*v_85, -29540*nu*v_24 + (6101/7)*nu*v_31 + (72270/7)*nu*v_89 - 565492/189*v_15 - 244438/189*v_16 - 18734/21*v_19*v_50 + (4379/21)*v_19 + (1256/9)*v_20 + 17870*v_21*v_50 - 18685/2*v_21 + 21670*v_22 - 11860/21*v_23 - 27650*v_24*v_50 + (23495/2)*v_24 + (399085/14)*v_25 + (277/14)*v_26 + (593/7)*v_27 + (1996/7)*v_28 + (140218/63)*v_29 + (463681/63)*v_30 - 107602/7*v_31*v_50 - 81499/7*v_31 + (84390/7)*v_50*v_89 + (102419/63)*v_82 + (33484/189)*v_87 - 92600/63*v_88 - 26970/7*v_89 + (24171/2)*v_90 + (14734/7)*v_91 - 168580/63*v_92),
        (-550836*log_infrared*v_104 + 6420*log_infrared*v_105 - 211860*log_infrared*v_106 - 291468/35*log_infrared*v_107 - 5136*log_infrared*v_108 + 635580*log_infrared*v_119 + 130968*log_infrared*v_120 - 173340*log_infrared*v_125 + (73616/105)*log_infrared*v_93 + (10272/7)*log_infrared*v_97 - 78540*log_one*v_112 - 660*log_one*v_113 - 5632*log_one*v_114 + 36960*log_one*v_122 + (2464/3)*log_one*v_94 + 1232*log_one*v_99 + (815425/2)*nu*v_100 - 3107335/2*nu*v_102 - 1802221/231*nu*v_103 - 3051835/132*nu*v_115 - 543075/4*nu*v_95 + (242465/462)*nu*v_96 + (1962221/378)*speed_squared*v_51 + (67400588/2079)*speed_squared*v_69 + (37100731/63)*v_1*v_87 + (222743/14)*v_1*v_88 - 1013545/2*v_100*v_101 - 738205*v_100*v_50 - 431535/8*v_100 + (4194545/8)*v_101*v_102 + (859813/154)*v_101*v_103 + (20024/3)*v_101*v_104 - 4288997/693*v_101*v_105 - 2837905/18*v_101*v_106 + (6169586/2079)*v_101*v_107 - 1091025/77*v_101*v_108 + (3940175/66)*v_101*v_115 - 304200*v_101*v_116 + 600170*v_101*v_117 - 7915845/8*v_101*v_118 - 1279055/7*v_101*v_119 + (39033466/2079)*v_101*v_120 - 11106584/77*v_101*v_123 + (8933555/14)*v_101*v_124 + (7976478/77)*v_101*v_125 - 332774/2079*v_101*v_93 + (291525/2)*v_101*v_95 - 991625/462*v_101*v_96 + (1324/21)*v_101*v_97 + (4224505/8)*v_102*v_50 + 162164*v_102 - 5782457/462*v_103*v_50 + (586346/231)*v_103 + (16853327/21)*v_104*v_50 + (2288999603/420)*v_104 + (17751565/693)*v_105*v_50 - 237796133/3465*v_105 + (132343009/45)*v_106 + (687289069/5775)*v_107 + (5034786506/10395)*v_108 - 5540535/32*v_109*v_110 + (64575/32)*v_109*v_111 - 1946475/16*v_109*v_112 - 67527/16*v_109*v_113 - 41205/2*v_109*v_114 + (6392925/32)*v_109*v_121 + (559035/8)*v_109*v_122 - 1743525/32*v_109*v_126 - 369*v_109*v_94 + (20787/8)*v_109*v_99 + (87042413/84)*v_110 - 80092367/2772*v_111 + (265072075/252)*v_112 + (769895575/8316)*v_113 + (2113155206/10395)*v_114 - 1350365/66*v_115*v_50 + (137365/22)*v_115 - 111405/2*v_116*v_50 - 272715/8*v_116 + 475840*v_117*v_50 + (270555/4)*v_117 - 3680860/7*v_118*v_50 - 21642213/56*v_118 - 129587027/20*v_119 - 6432768974/3465*v_120 - 40967277/28*v_121 - 4256739731/4158*v_122 + (54903889/308)*v_123*v_50 - 2316245/33*v_123 + (16398965/56)*v_124 + (698715286/385)*v_125 + (167326769/308)*v_126 + (172960905/56)*v_17*v_42 - 823165/2*v_17*v_86 + 165570*v_18*v_41 + (148779689/462)*v_18*v_43 - 102228425/56*v_26*v_3 - 5498078/297*v_3*v_87 - 9385205/56*v_3*v_90 - 6722107/22*v_3*v_92 - 30694/99*v_50*v_93 + (671775/2)*v_50*v_95 + (707195/462)*v_50*v_96 + (12979507/198)*v_51*v_7 + (331980466/51975)*v_93 - 3700017/385*v_94 + 13650*v_95 - 15360/77*v_96 - 69439198/945*v_97 - 53956036/945*v_99, (92448/5)*log_infrared*v_128 - 482784/5*log_infrared*v_133 + 593208*log_infrared*v_135 + 256800*log_infrared*v_136 + 89880*log_infrared*v_145 - 539280*log_infrared*v_146 + 15136*log_one*v_129 - 21648*log_one*v_138 + 90640*log_one*v_140 + (432705/2)*nu*v_127 - 640490*nu*v_131 + (18841915/14)*nu*v_134 - 224150*nu*v_141 - 36007756/231*nu*v_143 + (10772675/462)*radial_speed*v_137 - 12328625/231*radial_speed*v_149 - 152037686/2079*radial_speed*v_150 - 520910/231*radial_speed*v_51 - 175110*v_101*v_127 + (476464/77)*v_101*v_128 - 7867150/231*v_101*v_130 + 582380*v_101*v_131 + (6374624/297)*v_101*v_133 - 706180*v_101*v_134 - 3740372/21*v_101*v_135 + (2212270/21)*v_101*v_136 + 262900*v_101*v_141 - 623640*v_101*v_142 + (6799568/77)*v_101*v_143 + (16424685/14)*v_101*v_144 - 59927348/693*v_101*v_145 + (6718414/21)*v_101*v_146 - 4264738/7*v_101*v_151 + (108363/8)*v_109*v_129 - 291879/8*v_109*v_138 + (1278585/8)*v_109*v_139 + (812415/8)*v_109*v_140 - 581175/4*v_109*v_148 + (9098354/7)*v_12*v_28 - 23916160/63*v_12*v_87 + (6469009/21)*v_12*v_88 - 6693684/7*v_12*v_91 - 998985*v_127*v_50 + (15795/4)*v_127 - 21939491872/51975*v_128 - 3114998318/10395*v_129 - 156700/77*v_130 + 2466670*v_131*v_50 + (46515/4)*v_131 + (2632860976/2475)*v_133 - 20989495/14*v_134*v_50 + (726671/14)*v_134 - 19256801/21*v_135*v_50 - 542604821/105*v_135 - 857775524/315*v_136 + (6963825314/10395)*v_138 - 36033806/21*v_139 - 86206273/63*v_140 + 632100*v_141*v_50 + 14250*v_141 - 2043210*v_142*v_50 - 52485/2*v_142 + (5629601/77)*v_143*v_50 + (1319966/231)*v_143 + (33103365/14)*v_144*v_50 - 370794/7*v_144 + (42441547/693)*v_145*v_50 - 2856315494/3465*v_145 + (507183709/105)*v_146 + v_147*v_152 - 47690023/198*v_147 + (8484815/6)*v_148 - 40545/7*v_151 - 17806350/7*v_32*v_42 + 617805*v_32*v_86, (380064/35)*log_infrared*v_132 + 102720*log_infrared*v_155 - 397184/105*log_infrared*v_44 - 154080*log_infrared*v_53 - 51360/7*log_infrared*v_54 - 66768*log_infrared*v_55 - 22968*log_one*v_154 + 792*log_one*v_49 - 6688/3*log_one*v_98 - 55950*nu*v_46 - 1374425/14*nu*v_52 + (1331128/231)*nu*v_66 - 12307934/2079*v_101*v_132 - 7867628/63*v_101*v_155 + (2003480/2079)*v_101*v_44 + 56745*v_101*v_46 + (861625/231)*v_101*v_48 + (1015325/4)*v_101*v_52 + (2957330/21)*v_101*v_53 + (7763792/693)*v_101*v_54 + (858028/63)*v_101*v_55 - 181340*v_101*v_56 + 175700*v_101*v_59 - 415600/7*v_101*v_60 - 2333995/231*v_101*v_66 + (1058338/7)*v_101*v_70 - 376194*v_101*v_72 - 581175/16*v_109*v_153 - 156825/8*v_109*v_154 + (12915/4)*v_109*v_49 - 27675/16*v_109*v_58 - 6109/4*v_109*v_98 - 486649252/5775*v_132 - 309457/231*v_137 + (1094774/231)*v_149 + (27261896/2079)*v_150 + v_152*v_63 + (18307280/21)*v_153 + (307775081/630)*v_154 + (1935133/63)*v_155*v_50 - 242989352/315*v_155 - 120235*v_3*v_41 - 1421639/14*v_3*v_43 + (221587064/5775)*v_44 + 370125*v_46*v_50 - 11145/2*v_46 + (1458/77)*v_48 - 1498012207/20790*v_49 - 2765692/693*v_50*v_54 + 573645*v_50*v_59 + (2760155/14)*v_50*v_70 - 10686017/2079*v_51 - 161579/2*v_52 + (47944115/42)*v_53 + (190707716/3465)*v_54 + (52882576/105)*v_55 + (27555/4)*v_56 + 150755*v_57 + (39264979/1386)*v_58 - 9435/4*v_59 + (1685/14)*v_60 + (215675/7)*v_61 + (6303461/28)*v_62 - 59931535/126*v_63 - 820765*v_64 + (11303175/28)*v_65 + (171607/77)*v_66 - 2237216/231*v_67 - 393733/21*v_68 - 3046709/63*v_69 - 86913/2*v_70 - 911425/7*v_71 + (3418703/28)*v_72 - 16049057/28*v_73 + (533345348/10395)*v_98),
    )

def M3_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = nu*potential
    v_1 = nu*speed_squared
    v_2 = 2*nu
    v_3 = potential**2
    v_4 = speed_squared**2
    v_5 = radial_speed**2
    v_6 = potential*v_5
    v_7 = nu**2
    v_8 = potential*radial_speed
    v_9 = radial_speed*speed_squared
    return (
        (1, 0, 0, 0),
        (-5/6*potential + (5/6)*speed_squared + (13/6)*v_0 - 19/6*v_1, radial_speed*v_2 - radial_speed, 1 - v_2, 0),
        ((531/440)*nu*potential*v_5 - 1591/132*nu*v_3 - 7319/1320*nu*v_4 - 17371/1320*potential*speed_squared*v_7 + (3853/1320)*potential*speed_squared - 14257/1320*potential*v_1 + (235/66)*v_3*v_7 - 47/33*v_3 + (5501/440)*v_4*v_7 + (257/440)*v_4 - 1347/440*v_6*v_7 - 247/1320*v_6, (8689/660)*radial_speed*v_0 + (107/22)*radial_speed*v_1 + (1389/220)*v_7*v_8 - 102/11*v_7*v_9 - 2461/660*v_8 - 13/22*v_9, (4/11)*nu*v_5 - 483/55*potential*v_7 + (1949/330)*potential + (504/55)*speed_squared*v_7 + (61/110)*speed_squared + (62/165)*v_0 - 519/110*v_1 - 3/11*v_5*v_7 - 1/11*v_5, -52/55*nu*radial_speed + (39/55)*radial_speed*v_7 + (13/55)*radial_speed),
    )

def M3_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*radial_speed
    v_1 = nu*potential
    v_2 = nu*speed_squared
    v_3 = radial_speed**3
    v_4 = potential*v_3
    v_5 = potential**2
    v_6 = radial_speed*v_5
    v_7 = nu**2
    v_8 = speed_squared*v_7
    v_9 = speed_squared**2
    v_10 = radial_speed**2
    v_11 = potential*v_10
    v_12 = radial_speed*speed_squared
    return (
        (0, 3, 0, 0),
        ((13/6)*nu*v_0 + (1/6)*v_0, -7/2*potential + (3/2)*speed_squared + (17/2)*v_1 - 15/2*v_2, 0, 1 - 2*nu),
        ((1865/132)*nu*v_6 + (423/440)*speed_squared*v_0 + (5539/1320)*v_0*v_2 - 10603/1320*v_0*v_8 - 1153/440*v_1*v_3 + (1181/440)*v_4*v_7 + (247/440)*v_4 + (455/44)*v_6*v_7 + (499/132)*v_6, (1981/1320)*nu*potential*v_10 - 3701/66*nu*v_5 - 5179/440*nu*v_9 - 15937/440*potential*speed_squared*v_7 + (4633/1320)*potential*speed_squared - 20677/1320*potential*v_2 - 3259/440*v_11*v_7 - 4579/1320*v_11 + (789/44)*v_5*v_7 - 1103/132*v_5 + (12423/440)*v_7*v_9 + (511/440)*v_9, (6023/330)*nu*potential*radial_speed + (56/55)*nu*radial_speed*speed_squared + (794/165)*potential*radial_speed - 887/110*v_0*v_7 - 42/55*v_12*v_7 - 14/55*v_12, -84/55*nu*v_10 - 522/55*potential*v_7 + (1871/330)*potential + (87/110)*speed_squared + (218/165)*v_1 + (63/55)*v_10*v_7 + (21/55)*v_10 - 623/110*v_2 + (543/55)*v_8),
    )

def M3_7(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = radial_speed**5
    v_1 = potential**3
    v_2 = radial_speed*v_1
    v_3 = speed_squared**2
    v_4 = radial_speed**3
    v_5 = potential*v_4
    v_6 = speed_squared*v_5
    v_7 = potential**2
    v_8 = v_4*v_7
    v_9 = radial_speed**4
    v_10 = potential*v_9
    v_11 = potential*v_3
    v_12 = speed_squared*v_7
    v_13 = radial_speed**2
    v_14 = potential*v_13
    v_15 = v_13*v_7
    v_16 = potential*speed_squared
    v_17 = radial_speed*v_7
    v_18 = radial_speed**7
    v_19 = potential**4
    v_20 = radial_speed*v_19
    v_21 = nu*v_20
    v_22 = speed_squared**3
    v_23 = v_0*v_7
    v_24 = v_1*v_4
    v_25 = potential*v_22
    v_26 = radial_speed*v_25
    v_27 = nu*v_26
    v_28 = potential*v_0
    v_29 = speed_squared*v_28
    v_30 = nu*v_29
    v_31 = speed_squared*v_2
    v_32 = nu*v_31
    v_33 = nu*v_24
    v_34 = v_11*v_4
    v_35 = v_17*v_3
    v_36 = speed_squared*v_8
    v_37 = nu*v_36
    v_38 = radial_speed**6
    v_39 = potential*v_38
    v_40 = speed_squared*v_1
    v_41 = nu*v_7*v_9
    v_42 = nu*v_3*v_7
    v_43 = v_1*v_13
    v_44 = v_11*v_13
    v_45 = v_12*v_13
    v_46 = nu*v_28
    v_47 = nu*v_2
    v_48 = radial_speed*v_11
    v_49 = radial_speed*v_12
    v_50 = nu*v_8
    v_51 = nu*v_1
    v_52 = nu*v_15
    v_53 = radial_speed**9
    v_54 = potential**5
    v_55 = radial_speed*v_54
    v_56 = potential*v_53
    v_57 = speed_squared**4
    v_58 = speed_squared*v_20
    v_59 = potential*v_57
    v_60 = nu*v_19
    v_61 = nu**2
    v_62 = v_17*v_22
    v_63 = v_0*v_12
    v_64 = speed_squared*v_24
    v_65 = potential*radial_speed**8
    v_66 = speed_squared*v_19
    v_67 = v_16*v_38
    v_68 = v_38*v_7
    v_69 = v_22*v_7
    v_70 = v_1*v_9
    v_71 = v_1*v_3
    v_72 = v_13*v_19
    v_73 = v_14*v_22
    v_74 = v_10*v_3
    v_75 = v_12*v_9
    v_76 = v_13*v_40
    v_77 = nu*v_40
    v_78 = v_15*v_3
    v_79 = potential*v_18
    v_80 = speed_squared*v_10
    return (
        (4725*potential*radial_speed*v_3 + 31185*potential*v_0 + 756*radial_speed*speed_squared*v_7 - 882*v_2 - 28350*v_6 - 3780*v_8, 35910*speed_squared*v_14 + 618*v_1 - 53865*v_10 - 2565*v_11 + 306*v_12 + 630*v_15, -13230*radial_speed*v_16 + 2520*v_17 + 30870*v_5, 1134*potential*speed_squared - 5670*v_14 - 588*v_7),
        (90090*nu*potential*v_18 + 66150*nu*potential*v_3*v_4 + 29637*nu*radial_speed*v_3*v_7 + 227115*nu*v_0*v_7 + 5250*potential*radial_speed*v_22 + 10395*potential*speed_squared*v_0 + (45045/2)*potential*v_18 + 16173*radial_speed*speed_squared*v_1 + (48550/3)*radial_speed*v_19 + 449670*speed_squared*v_4*v_7 - 5780/3*v_21 - 555480*v_23 - 32508*v_24 - 7350*v_27 - 145530*v_30 - 7605*v_32 - 2709*v_33 - 51975/2*v_34 - 65430*v_35 - 198240*v_37, 155925*nu*potential*speed_squared*v_9 + 2475*nu*potential*v_22 + 7257*nu*speed_squared*v_1 + 218079*nu*speed_squared*v_13*v_7 + 32*nu*v_19 - 114345*nu*v_39 - 20547*nu*v_43 - 51975*nu*v_44 + 138915*potential*speed_squared*v_9 + 130662*v_1*v_13 - 6382*v_19 - 360*v_25 + 28926*v_3*v_7 - 322245/2*v_39 - 20247*v_40 - 375165*v_41 - 11502*v_42 - 38745/2*v_44 - 490473*v_45 + 855675*v_7*v_9, 11340*nu*v_48 - 63504*nu*v_49 - 51660*nu*v_6 - 83916*v_2 + 175770*v_28 + 45360*v_46 + 19278*v_47 + 21735*v_48 + 136710*v_49 + 202860*v_50 - 148365*v_6 - 396522*v_8, 3780*nu*potential*speed_squared*v_13 + 2652*nu*speed_squared*v_7 - 3780*nu*v_10 - 432*nu*v_11 + 38745*potential*speed_squared*v_13 + 7640*v_1 - 55440*v_10 - 2997*v_11 - 5064*v_12 + 43218*v_13*v_7 - 1714*v_51 - 31626*v_52),
        (2232594*nu*potential*speed_squared*v_18 + (1091475/2)*nu*potential*v_22*v_4 + (36796123/165)*nu*radial_speed*speed_squared*v_19 + (7497723/110)*nu*radial_speed*v_22*v_7 - 1085595/22*nu*radial_speed*v_59 + 3116421*nu*speed_squared*v_0*v_7 + 2803431*nu*speed_squared*v_1*v_4 - 2584008*nu*v_18*v_7 - 764113/66*nu*v_55 - 4041765/4*nu*v_56 + (70665/22)*potential*radial_speed*v_57*v_61 + (131355/22)*potential*radial_speed*v_57 + (1606059/2)*potential*speed_squared*v_18*v_61 + (3444147/8)*potential*v_0*v_3 + (80325/2)*potential*v_22*v_4*v_61 + (3034395/8)*potential*v_53 + (6949827/55)*radial_speed*v_1*v_3*v_61 + (25785054/55)*radial_speed*v_1*v_3 + (2351559/2)*v_0*v_1*v_61 + (16915101/4)*v_0*v_1 - 4074294*v_0*v_51 - 2818179/4*v_16*v_18 + 874251*v_18*v_61*v_7 + (1323189/2)*v_18*v_7 + 31118*v_19*v_4*v_61 + 901510*v_19*v_4 - 193725/2*v_22*v_5 - 782271/2*v_28*v_3*v_61 + (1108005/2)*v_3*v_4*v_61*v_7 + 1007550*v_3*v_4*v_7 - 7002639/4*v_3*v_46 - 16898841/55*v_3*v_47 - 1981395/2*v_3*v_50 - 441043*v_4*v_60 - 28570/11*v_55*v_61 - 3691306/33*v_55 - 466830*v_56*v_61 - 7695301/165*v_58*v_61 - 15668544/55*v_58 - 3018123/55*v_61*v_62 - 2613429/2*v_61*v_63 - 1929489/2*v_61*v_64 - 6660096/55*v_62 - 3524013/2*v_63 - 3318981*v_64, -11802159/4*nu*v_12*v_9 + (2252873/66)*nu*v_54 + (197895/11)*nu*v_59 + (7080255/4)*nu*v_65 - 3303846*nu*v_67 + (12469383/4)*nu*v_68 - 1858047/110*nu*v_69 - 927255/2*nu*v_73 + (8326395/4)*nu*v_74 - 18335407/165*speed_squared*v_60 + (2639908/3)*v_13*v_60 - 2587923*v_13*v_77 + (4466369/55)*v_3*v_51 + (1260495/2)*v_3*v_52 + 6159102*v_51*v_9 - 24678/11*v_54*v_61 + (303650/33)*v_54 + (78615/22)*v_59*v_61 - 97215/22*v_59 + 1130220*v_61*v_65 + (1408028/55)*v_61*v_66 - 3983931/2*v_61*v_67 - 2910411/4*v_61*v_68 + (143667/55)*v_61*v_69 - 3587823/2*v_61*v_70 - 1694868/55*v_61*v_71 - 128971*v_61*v_72 - 334845/2*v_61*v_73 + (2112075/2)*v_61*v_74 + (3211623/4)*v_61*v_75 + (1739583/2)*v_61*v_76 - 196965*v_61*v_78 - 7391475/8*v_65 + (35378998/165)*v_66 + (6370371/4)*v_67 + (2900853/4)*v_68 + (1838469/55)*v_69 - 21344001/4*v_70 - 9529406/55*v_71 - 5108848/3*v_72 + (304815/2)*v_73 - 6897555/8*v_74 + (1894131/4)*v_75 + 2990169*v_76 - 508716*v_78, -794781*nu*v_23 - 1317015/2*nu*v_34 - 75807*nu*v_35 - 942480*nu*v_79 + 72664*v_20*v_61 + (2054932/3)*v_20 - 1013230/3*v_21 + 32697*v_23*v_61 - 1567926*v_23 + 862218*v_24*v_61 + 1575294*v_24 + 68670*v_26*v_61 - 51450*v_26 + (183855/2)*v_27 + 1299564*v_29*v_61 - 4044033/4*v_29 + 1398978*v_30 - 166422*v_31*v_61 - 552472*v_31 + 521596*v_32 - 2665950*v_33 - 602910*v_34*v_61 + (893655/2)*v_34 - 43308*v_35*v_61 + 2952*v_35 + 48384*v_36*v_61 + 757791*v_36 + 527949*v_37 - 790020*v_61*v_79 + (2657655/4)*v_79, (19845/2)*nu*potential*v_13*v_3 + 115605*nu*potential*v_38 + 146646*nu*speed_squared*v_13*v_7 + 189753*nu*v_1*v_13 + (78884/15)*nu*v_19 - 453/2*nu*v_25 - 84735*nu*v_80 + (683865/4)*potential*speed_squared*v_9 + 100170*potential*v_13*v_3*v_61 + 2598*potential*v_22 + 177660*potential*v_38*v_61 + 64302*v_1*v_13 - 9876/5*v_19*v_61 - 438716/15*v_19 - 5652*v_25*v_61 + (62796/5)*v_3*v_61*v_7 + (55692/5)*v_3*v_7 - 552195/4*v_39 - 21894/5*v_40*v_61 - 59208/5*v_40 - 379629/2*v_41 - 38328/5*v_42 - 93024*v_43*v_61 - 106785/2*v_44 - 82764*v_45*v_61 - 284850*v_45 + (172683/2)*v_61*v_7*v_9 - 266490*v_61*v_80 + (1139571/2)*v_7*v_9 - 1753/5*v_77),
    )

def M3_8(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**4
    v_1 = radial_speed**6
    v_2 = potential*v_1
    v_3 = speed_squared**3
    v_4 = potential*v_3
    v_5 = potential**3
    v_6 = speed_squared*v_5
    v_7 = radial_speed**4
    v_8 = potential*v_7
    v_9 = potential**2
    v_10 = speed_squared**2
    v_11 = v_10*v_9
    v_12 = radial_speed**2
    v_13 = v_12*v_5
    v_14 = potential*v_10
    v_15 = v_12*v_14
    v_16 = v_12*v_9
    v_17 = speed_squared*v_16
    v_18 = radial_speed**5
    v_19 = 15120*radial_speed
    v_20 = radial_speed**3
    v_21 = potential*v_20
    v_22 = speed_squared*v_21
    v_23 = speed_squared*v_9
    v_24 = radial_speed*v_23
    v_25 = potential*speed_squared
    v_26 = potential**5
    v_27 = nu*v_26
    v_28 = radial_speed**8
    v_29 = potential*v_28
    v_30 = speed_squared**4
    v_31 = potential*v_30
    v_32 = speed_squared*v_0
    v_33 = nu*v_29
    v_34 = nu*v_31
    v_35 = nu*v_32
    v_36 = speed_squared*v_2
    v_37 = v_1*v_9
    v_38 = v_3*v_9
    v_39 = v_5*v_7
    v_40 = v_10*v_5
    v_41 = v_0*v_12
    v_42 = nu*v_36
    v_43 = nu*v_38
    v_44 = nu*v_40
    v_45 = nu*v_41
    v_46 = v_12*v_4
    v_47 = v_10*v_8
    v_48 = v_23*v_7
    v_49 = v_12*v_6
    v_50 = nu*v_46
    v_51 = nu*v_48
    v_52 = nu*v_49
    v_53 = v_11*v_12
    v_54 = radial_speed**7
    v_55 = radial_speed*v_0
    v_56 = nu*v_55
    v_57 = radial_speed*v_4
    v_58 = potential*v_18
    v_59 = speed_squared*v_58
    v_60 = v_18*v_9
    v_61 = v_20*v_5
    v_62 = nu*v_57
    v_63 = nu*v_59
    v_64 = radial_speed*v_6
    v_65 = nu*v_64
    v_66 = radial_speed*v_11
    v_67 = v_20*v_9
    v_68 = speed_squared*v_67
    v_69 = nu*v_68
    v_70 = nu*v_0
    v_71 = nu*v_2
    v_72 = nu*v_11
    v_73 = nu*v_13
    v_74 = radial_speed*v_5
    v_75 = nu*v_58
    v_76 = radial_speed*v_14
    v_77 = potential**6
    v_78 = potential*radial_speed**10
    v_79 = potential*speed_squared**5
    v_80 = speed_squared*v_26
    v_81 = speed_squared*v_29
    v_82 = nu**2
    v_83 = v_28*v_9
    v_84 = v_30*v_9
    v_85 = v_1*v_5
    v_86 = v_3*v_5
    v_87 = v_0*v_7
    v_88 = v_0*v_10
    v_89 = v_12*v_26
    v_90 = v_12*v_31
    v_91 = v_4*v_7
    v_92 = v_10*v_2
    v_93 = v_1*v_23
    v_94 = v_6*v_7
    v_95 = speed_squared*v_41
    v_96 = v_16*v_3
    v_97 = v_11*v_7
    v_98 = v_10*v_13
    v_99 = radial_speed**9
    v_100 = potential*v_99
    v_101 = potential*v_54
    v_102 = radial_speed*v_32
    v_103 = v_54*v_9
    v_104 = radial_speed*v_38
    v_105 = v_18*v_23
    v_106 = v_20*v_6
    v_107 = v_14*v_20
    return (
        (467775*speed_squared*v_8 + 264*v_0 - 1404*v_11 + 18900*v_13 - 127575*v_15 + 11340*v_17 - 405405*v_2 + 4725*v_4 - 1944*v_6, 103950*potential*radial_speed*v_10 + 686070*potential*v_18 - v_19*v_5 + 64260*v_20*v_9 - 623700*v_22 - 34020*v_24, 257040*v_12*v_25 - 18360*v_14 - 68040*v_16 + 12960*v_23 + 480*v_5 - 385560*v_8, -30240*radial_speed*v_25 + v_19*v_9 + 70560*v_21),
        (-3648645*nu*v_37 - 229110*nu*v_39 - 1455300*nu*v_47 - 946755*nu*v_53 - 32572/3*v_26 + (4100/3)*v_27 - 675675/2*v_29 + 5250*v_31 + (74308/3)*v_32 - 1351350*v_33 - 7350*v_34 + (4012/3)*v_35 + (45045/2)*v_36 + 8383095*v_37 - 72480*v_38 + 1581069*v_39 + 60255*v_40 - 300004*v_41 + 2522520*v_42 + 28032*v_43 - 24606*v_44 + 49976*v_45 - 250425/2*v_46 + (675675/2)*v_47 - 8872740*v_48 - 974934*v_49 + 264600*v_50 + 3923640*v_51 + 297792*v_52 + 2193885*v_53, 1289925*nu*potential*v_10*v_20 + 1756755*nu*potential*v_54 + 603855*nu*radial_speed*v_10*v_9 + 5882625*nu*v_18*v_9 + 719460*nu*v_20*v_5 + 652050*potential*v_10*v_20 + 2162160*potential*v_54 + 1221048*radial_speed*speed_squared*v_5 + 89492*radial_speed*v_0 + 10295100*speed_squared*v_20*v_9 - 5488*v_56 - 20475*v_57 - 2463615*v_59 - 12674475*v_60 - 3503556*v_61 - 143325*v_62 - 2837835*v_63 - 344736*v_65 - 1497609*v_66 - 4649400*v_69, 1003590*nu*potential*speed_squared*v_7 + 16290*nu*potential*v_3 + 1621188*nu*speed_squared*v_12*v_9 + 67416*nu*speed_squared*v_5 - 338310*nu*v_15 - 3126060*nu*v_7*v_9 + 2491965*potential*speed_squared*v_7 + 21015*potential*v_3 + 51256*v_0 + 191646*v_10*v_9 + 2029860*v_12*v_5 - 635985*v_15 - 3336012*v_17 - 2255715*v_2 - 285996*v_6 + 5878170*v_7*v_9 - 12560*v_70 - 727650*v_71 - 67068*v_72 - 516996*v_73, -93240*nu*v_22 - 132624*nu*v_24 + 506520*nu*v_67 + 74608*nu*v_74 + 21060*nu*v_76 - 641340*v_22 + 219780*v_24 + 674730*v_58 - 711396*v_67 - 257048*v_74 + 79380*v_75 + 114210*v_76),
        (-59025645/4*nu*v_4*v_7 - 69096441*nu*v_6*v_7 - 158102/33*nu*v_77 + (68710005/4)*nu*v_78 - 1085595/22*nu*v_79 + (91298655/2)*nu*v_83 + (4578249/55)*nu*v_84 + (154714329/2)*nu*v_85 - 14630574/55*nu*v_86 - 138677301/2*nu*v_93 - 47649078/11*nu*v_96 - 30578531/165*speed_squared*v_27 - 170331525/4*speed_squared*v_33 - 451445668/55*speed_squared*v_45 + (69608344/165)*v_10*v_70 + (153546939/4)*v_10*v_71 + (1439152659/110)*v_10*v_73 + (15908823/55)*v_12*v_27 + (22894515/11)*v_12*v_34 + 13472228*v_7*v_70 + 31585680*v_7*v_72 + (34696/33)*v_77*v_82 + (4759840/33)*v_77 + 7936110*v_78*v_82 - 51584715/8*v_78 + (70665/22)*v_79*v_82 + (131355/22)*v_79 + (3952807/165)*v_80*v_82 - 12713026/165*v_80 - 32493825/2*v_81*v_82 + (111854925/8)*v_81 - 27317745/2*v_82*v_83 - 2111748/55*v_82*v_84 - 44481843/2*v_82*v_85 + (6291798/55)*v_82*v_86 - 1884736*v_82*v_87 - 17828068/165*v_82*v_88 + (4339569/55)*v_82*v_89 + (1007370/11)*v_82*v_90 - 2397465*v_82*v_91 + 10705968*v_82*v_92 + (47089917/2)*v_82*v_93 + 22271931*v_82*v_94 + (101411986/55)*v_82*v_95 + (21271671/11)*v_82*v_96 - 12353445*v_82*v_97 - 525630393/110*v_82*v_98 - 22071105/2*v_83 - 7014396/55*v_84 - 153050841/2*v_85 + (33690201/55)*v_86 - 26674646*v_87 - 40800202/55*v_88 + (236448754/165)*v_89 - 3787560/11*v_90 + (25744635/8)*v_91 - 84228417/8*v_92 + (62380269/2)*v_93 + 79183494*v_94 + (770012472/55)*v_95 + (49905087/11)*v_96 - 22424445*v_97 - 1051216038/55*v_98, 63808290*nu*potential*speed_squared*v_54 + 14136255*nu*potential*v_20*v_3 + (358702412/55)*nu*radial_speed*speed_squared*v_0 + (23442792/11)*nu*radial_speed*v_3*v_9 + (145770219/2)*nu*speed_squared*v_18*v_9 + 72148677*nu*speed_squared*v_20*v_5 - 29582280*nu*v_100 - 57149190*nu*v_103 - 230896317/2*nu*v_18*v_5 + (3890250/11)*potential*radial_speed*v_30 + 37346400*potential*speed_squared*v_54*v_82 + (81324999/4)*potential*v_10*v_18 + 5851440*potential*v_20*v_3*v_82 + (59987655/4)*potential*v_99 + (113531976/55)*radial_speed*v_10*v_5*v_82 + (602985492/55)*radial_speed*v_10*v_5 + (5484334/55)*radial_speed*v_26*v_82 + (213400724/165)*radial_speed*v_26 - 209323766/165*radial_speed*v_27 - 3852450/11*radial_speed*v_31*v_82 - 26426925/22*radial_speed*v_34 - 728893971/110*radial_speed*v_44 - 30208815*speed_squared*v_101 + 4180725*v_0*v_20*v_82 + 44262925*v_0*v_20 + (8758881/2)*v_10*v_20*v_82*v_9 + (21841497/2)*v_10*v_20*v_9 - 24741612*v_10*v_58*v_82 - 95945283/2*v_10*v_75 - 18353790*v_100*v_82 - 82873094/55*v_102*v_82 - 746243328/55*v_102 - 9802170*v_103 - 1442916/11*v_104*v_82 - 20100660/11*v_104 - 28088613/2*v_105*v_82 - 12949821/2*v_105 - 21867534*v_106*v_82 - 76588962*v_106 + 32685786*v_18*v_5*v_82 + 96030726*v_18*v_5 - 10222065/2*v_20*v_4 - 24387571*v_20*v_70 - 51066783/2*v_20*v_72 + 10854270*v_54*v_82*v_9, 17084655*nu*potential*v_10*v_7 + (31584735/2)*nu*potential*v_28 + (2813985/22)*nu*potential*v_30 + 10935026*nu*v_0*v_12 + 17870940*nu*v_1*v_9 + 5013603*nu*v_10*v_12*v_9 + (26032667/55)*nu*v_10*v_5 + (50876828/165)*nu*v_26 + 51282834*nu*v_5*v_7 + (37914345/2)*potential*speed_squared*v_1 + 14036085*potential*v_10*v_7*v_82 + (4010895/2)*potential*v_12*v_3 + 12530700*potential*v_28*v_82 + (833985/11)*potential*v_30*v_82 + (8162408/55)*speed_squared*v_0*v_82 + (128553176/55)*speed_squared*v_0 + 5452731*speed_squared*v_12*v_5*v_82 + 16913493*speed_squared*v_12*v_5 + 22972365*v_1*v_9 + 1468260*v_10*v_12*v_82*v_9 + 1211220*v_10*v_12*v_9 - 2362432/55*v_26*v_82 - 136887152/165*v_26 - 20970495/2*v_29 + (5539458/55)*v_3*v_9 - 663165/11*v_31 - 36969124/55*v_35 - 23809275*v_36*v_82 - 103005*v_37*v_82 - 8758296/55*v_38*v_82 - 15353325*v_39*v_82 - 29863203*v_39 - 715614/55*v_40*v_82 - 55324778/55*v_40 - 2309124*v_41*v_82 - 18678344*v_41 - 28593810*v_42 - 12079632/55*v_43 - 2624265*v_46*v_82 - 21601755/2*v_47 - 1604826*v_48*v_82 - 16285662*v_48 - 3546270*v_50 - 18658062*v_51 - 19457811*v_52, -2214135*nu*v_101 - 1066905*nu*v_107 + 1177704*nu*v_60 - 4814466*nu*v_61 + (711288/5)*nu*v_66 - 2744280*v_101*v_82 + 2182950*v_101 - 2370060*v_107*v_82 + 1504440*v_107 + (923576/5)*v_55*v_82 + (6480632/5)*v_55 - 3353628/5*v_56 + 297270*v_57*v_82 - 171225*v_57 + 4763934*v_59*v_82 - 3377997*v_59 - 1288098*v_60*v_82 - 8331741*v_60 + 1834362*v_61*v_82 - 387030*v_61 + 112905*v_62 + 2855223*v_63 - 278016/5*v_64*v_82 + (1286248/5)*v_64 + (2697648/5)*v_65 - 2435076/5*v_66*v_82 - 3458997/5*v_66 + 1680372*v_68*v_82 + 6074568*v_68 - 1282158*v_69),
    )

def S2_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = nu*potential
    v_1 = nu*speed_squared
    v_2 = potential**2
    v_3 = speed_squared**2
    v_4 = radial_speed**2
    v_5 = potential*v_4
    v_6 = nu**2
    v_7 = potential*radial_speed
    v_8 = radial_speed*speed_squared
    return (
        (1, 0),
        ((27/14)*potential + (13/28)*speed_squared + (15/7)*v_0 - 17/7*v_1, -5/14*nu*radial_speed + (5/28)*radial_speed),
        (-1543/126*nu*v_2 - 11/3*nu*v_3 - 121/12*potential*speed_squared*v_6 + (671/252)*potential*speed_squared - 1297/126*potential*v_1 - 241/252*v_0*v_4 + (293/84)*v_2*v_6 - 43/252*v_2 + (505/56)*v_3*v_6 + (29/84)*v_3 - 335/84*v_5*v_6 - 5/252*v_5, (337/126)*radial_speed*v_0 - 25/24*radial_speed*v_1 - 173/84*v_6*v_7 + (25/14)*v_6*v_8 + (103/63)*v_7 + (25/168)*v_8),
    )

def S2_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*radial_speed
    v_1 = nu*potential
    v_2 = nu*speed_squared
    v_3 = speed_squared*v_0
    v_4 = radial_speed**3
    v_5 = potential*v_4
    v_6 = potential**2
    v_7 = radial_speed*v_6
    v_8 = nu**2
    v_9 = speed_squared**2
    v_10 = radial_speed**2
    return (
        (0, 1),
        ((15/14)*nu*v_0 + (27/28)*v_0, (7/4)*potential + (9/14)*speed_squared + (5/2)*v_1 - 39/14*v_2),
        ((89/9)*nu*v_7 + (87/56)*v_0*v_2 + (5/168)*v_1*v_4 - 99/28*v_3*v_8 + (13/56)*v_3 + (8/7)*v_5*v_8 + (5/84)*v_5 + (379/84)*v_7*v_8 + (449/126)*v_7, -2015/126*nu*v_6 - 113/24*nu*v_9 - 90/7*potential*speed_squared*v_8 + (667/168)*potential*speed_squared - 109/28*potential*v_10*v_8 + (4/21)*potential*v_10 - 1135/168*potential*v_2 - 1115/168*v_1*v_10 + (29/6)*v_6*v_8 - 275/252*v_6 + (605/56)*v_8*v_9 + (83/168)*v_9),
    )

def S2_5(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = 45*potential
    v_1 = radial_speed**3
    v_2 = potential**2
    v_3 = radial_speed*v_2
    v_4 = radial_speed**2
    v_5 = radial_speed**5
    v_6 = potential*v_5
    v_7 = potential**3
    v_8 = radial_speed*v_7
    v_9 = nu*v_8
    v_10 = speed_squared**2
    v_11 = potential*v_10
    v_12 = radial_speed*v_11
    v_13 = potential*speed_squared
    v_14 = v_1*v_13
    v_15 = speed_squared*v_3
    v_16 = v_1*v_2
    v_17 = nu*v_16
    v_18 = nu*v_7
    v_19 = radial_speed**4
    v_20 = potential*v_19
    v_21 = nu*v_11
    v_22 = v_2*v_4
    v_23 = potential*radial_speed**7
    v_24 = potential**4
    v_25 = radial_speed*v_24
    v_26 = speed_squared**3
    v_27 = potential*v_26
    v_28 = radial_speed*v_27
    v_29 = v_13*v_5
    v_30 = speed_squared*v_8
    v_31 = v_2*v_5
    v_32 = v_1*v_7
    v_33 = nu**2
    v_34 = v_1*v_11
    v_35 = v_10*v_3
    v_36 = speed_squared*v_16
    v_37 = radial_speed**6
    v_38 = speed_squared*v_7
    v_39 = v_13*v_19
    v_40 = v_19*v_2
    return (
        (105*potential*v_1 - radial_speed*speed_squared*v_0 + 30*v_3, 9*potential*speed_squared - v_0*v_4 - 8*v_2),
        ((990/7)*nu*v_12 - 630*nu*v_14 - 1755/7*nu*v_15 + 540*nu*v_6 + (4005/28)*v_12 - 840*v_14 + (1308/7)*v_15 - 468*v_16 + 810*v_17 + (3645/4)*v_6 - 4863/14*v_8 + (810/7)*v_9, 180*nu*potential*speed_squared*v_4 + (190/7)*nu*speed_squared*v_2 - 195*nu*v_20 - 276*nu*v_22 + 720*potential*speed_squared*v_4 + (1077/14)*speed_squared*v_2 - 1809/28*v_11 - 106/7*v_18 - 3705/4*v_20 - 135/7*v_21 - 609/2*v_22 + (155/14)*v_7),
        ((2805/2)*nu*v_23 - 47065/63*nu*v_25 + (1165/14)*nu*v_28 - 8775/4*nu*v_29 - 125/7*nu*v_31 - 3081/4*nu*v_35 + (11111/7)*speed_squared*v_17 + (132467/84)*speed_squared*v_9 - 156153/28*v_1*v_18 + (2115/4)*v_1*v_21 + (495/8)*v_23*v_33 + (825/4)*v_23 + (7267/21)*v_25*v_33 + (205409/126)*v_25 - 18075/56*v_28*v_33 - 235/14*v_28 - 10395/8*v_29*v_33 - 945/8*v_29 - 5714/7*v_30*v_33 - 38351/84*v_30 + (18195/4)*v_31*v_33 - 28270/7*v_31 + (26721/7)*v_32*v_33 - 156*v_32 + (11625/8)*v_33*v_34 + 738*v_33*v_35 - 64731/14*v_33*v_36 + (255/8)*v_34 + (171/4)*v_35 + (14890/7)*v_36, 7890*nu*potential*speed_squared*v_19 + (6095/28)*nu*potential*v_26 - 17745/4*nu*potential*v_37 + (161577/28)*nu*speed_squared*v_2*v_4 + (19093/84)*nu*speed_squared*v_7 - 2837/7*nu*v_10*v_2 - 7018/63*nu*v_24 - 228323/28*nu*v_40 + (21645/56)*potential*v_10*v_4 + (159/8)*potential*v_26*v_33 + (3735/8)*potential*v_33*v_37 + 105*potential*v_37 + (4170/7)*speed_squared*v_2*v_33*v_4 - 95577/28*speed_squared*v_22 + (149/14)*v_10*v_2*v_33 + (2815/14)*v_10*v_2 - 3105/56*v_11*v_33*v_4 - 155353/84*v_18*v_4 + (152945/28)*v_19*v_2 - 23895/7*v_21*v_4 - 191/21*v_24*v_33 + (28223/126)*v_24 - 869/28*v_27 - 116/7*v_33*v_38 - 2895/8*v_33*v_39 - 6042/7*v_33*v_4*v_7 - 1857/2*v_33*v_40 - 50131/84*v_38 - 4785/8*v_39 + (156761/42)*v_4*v_7),
    )

def S2_6(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**3
    v_1 = radial_speed**4
    v_2 = potential*v_1
    v_3 = speed_squared**2
    v_4 = potential*v_3
    v_5 = potential**2
    v_6 = radial_speed**2
    v_7 = v_5*v_6
    v_8 = radial_speed**3
    v_9 = potential*v_8
    v_10 = radial_speed*v_5
    v_11 = potential**4
    v_12 = nu*v_11
    v_13 = radial_speed**6
    v_14 = potential*v_13
    v_15 = speed_squared**3
    v_16 = speed_squared*v_0
    v_17 = nu*v_14
    v_18 = v_0*v_6
    v_19 = nu*v_18
    v_20 = v_4*v_6
    v_21 = radial_speed**5
    v_22 = potential*v_21
    v_23 = radial_speed*v_0
    v_24 = nu*v_22
    v_25 = radial_speed*v_4
    v_26 = speed_squared*v_9
    v_27 = speed_squared*v_5
    v_28 = radial_speed*v_27
    v_29 = v_5*v_8
    v_30 = potential**5
    v_31 = potential*radial_speed**8
    v_32 = potential*speed_squared**4
    v_33 = speed_squared*v_11
    v_34 = speed_squared*v_14
    v_35 = nu**2
    v_36 = v_13*v_5
    v_37 = v_15*v_5
    v_38 = v_0*v_1
    v_39 = v_0*v_3
    v_40 = v_11*v_6
    v_41 = potential*v_15
    v_42 = v_41*v_6
    v_43 = v_2*v_3
    v_44 = v_1*v_27
    v_45 = speed_squared*v_18
    v_46 = nu*v_41
    v_47 = v_3*v_7
    v_48 = potential*radial_speed**7
    v_49 = radial_speed*v_11
    v_50 = radial_speed*v_41
    v_51 = speed_squared*v_22
    v_52 = radial_speed*v_16
    v_53 = v_21*v_5
    v_54 = v_0*v_8
    v_55 = v_4*v_8
    v_56 = v_10*v_3
    v_57 = v_27*v_8
    return (
        (630*potential*speed_squared*v_6 + 66*speed_squared*v_5 - 22*v_0 - 945*v_2 - 45*v_4 - 420*v_7, -180*potential*radial_speed*speed_squared + 150*v_10 + 420*v_9),
        (8370*nu*potential*speed_squared*v_1 + (990/7)*nu*potential*v_15 + (1409/7)*nu*speed_squared*v_0 + 5346*nu*speed_squared*v_5*v_6 - 9915*nu*v_1*v_5 - 2880*nu*v_20 - 1854/7*nu*v_3*v_5 + (48465/4)*potential*speed_squared*v_1 + (4005/28)*potential*v_15 - 2571*speed_squared*v_7 + 5421*v_0*v_6 + 4410*v_1*v_5 + (2970/7)*v_11 - 396/7*v_12 - 40095/4*v_14 - 5440/7*v_16 - 5940*v_17 - 2421*v_19 - 14085/4*v_20 + (1011/7)*v_3*v_5, (4252/7)*nu*v_23 + (4185/7)*nu*v_25 - 2670*nu*v_26 - 7731/7*nu*v_28 + 3690*nu*v_29 + (18495/2)*v_22 - 2252/7*v_23 + 2295*v_24 + (26685/14)*v_25 - 9585*v_26 - 12945/7*v_28 + 3513*v_29),
        ((13819/126)*nu*v_30 - 36465/2*nu*v_31 + (1165/14)*nu*v_32 + (54405/28)*nu*v_36 - 9244/7*nu*v_37 + (171151/2)*nu*v_38 + (15181/6)*nu*v_39 - 31455/2*nu*v_43 - 675855/28*nu*v_44 + (67293/4)*nu*v_47 - 9754/9*speed_squared*v_12 + (135795/4)*speed_squared*v_17 - 305604/7*speed_squared*v_19 + (1515352/63)*v_12*v_6 - 2852/21*v_30*v_35 - 214034/63*v_30 - 6435/8*v_31*v_35 - 10725/4*v_31 - 18075/56*v_32*v_35 - 235/14*v_32 + (8107/21)*v_33*v_35 + (277138/63)*v_33 + (58905/4)*v_34*v_35 + (21945/8)*v_34 - 230985/4*v_35*v_36 + (14853/28)*v_35*v_37 - 114891/2*v_35*v_38 - 6859/14*v_35*v_39 - 202009/21*v_35*v_40 + (26475/4)*v_35*v_42 - 19575*v_35*v_43 + (144465/2)*v_35*v_44 + (166752/7)*v_35*v_45 - 550125/28*v_35*v_47 + (966285/14)*v_36 + (85/7)*v_37 + (48097/4)*v_38 - 27319/42*v_39 - 1793458/63*v_40 + (1705/8)*v_42 - 1755/2*v_43 - 1750365/28*v_44 + (1422/7)*v_45 + (4015/4)*v_46*v_6 + (72231/7)*v_47, -205432/21*nu*radial_speed*v_16 + (200805/4)*nu*v_48 + (1348845/14)*nu*v_53 + (176636/7)*nu*v_54 + (223935/4)*nu*v_55 + (439449/28)*nu*v_56 - 184539/2*nu*v_57 + (139597/63)*radial_speed*v_12 - 219305/28*radial_speed*v_46 - 399285/4*speed_squared*v_24 - 20295/4*v_35*v_48 + (27455/21)*v_35*v_49 - 14925/28*v_35*v_50 + (19035/4)*v_35*v_51 - 12956/7*v_35*v_52 + (54405/4)*v_35*v_53 + (107475/7)*v_35*v_54 + (1575/4)*v_35*v_55 + (14337/14)*v_35*v_56 - 167241/14*v_35*v_57 - 3795/4*v_48 - 471550/63*v_49 + (6380/7)*v_50 + 5895*v_51 + (494524/21)*v_52 - 2249115/28*v_53 - 62486*v_54 - 20265/4*v_55 - 79167/7*v_56 + (501729/7)*v_57),
    )

def M4_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = nu**2
    return (
        (1 - 3*nu, 0, 0, 0, 0),
        ((61/11)*nu*potential - 147/22*nu*speed_squared - 105/11*potential*v_0 - 10/11*potential + (279/22)*speed_squared*v_0 + (103/110)*speed_squared, (72/11)*nu*radial_speed - 72/11*radial_speed*v_0 - 72/55*radial_speed, -78/11*nu + (78/11)*v_0 + 78/55, 0, 0),
    )

def M4_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*radial_speed
    v_1 = nu**2
    return (
        (0, 4 - 12*nu, 0, 0, 0),
        ((14/11)*nu*v_0 - 102/11*v_0*v_1 + (19/55)*v_0, (328/11)*nu*potential - 222/11*nu*speed_squared - 504/11*potential*v_1 - 284/55*potential + (486/11)*speed_squared*v_1 + (134/55)*speed_squared, (60/11)*nu*radial_speed - 60/11*radial_speed*v_1 - 12/11*radial_speed, -156/11*nu + (156/11)*v_1 + 156/55, 0),
    )

def M4_9(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = radial_speed**7
    v_1 = potential**4
    v_2 = potential*v_0
    v_3 = nu*v_2
    v_4 = radial_speed*v_1
    v_5 = nu*v_4
    v_6 = speed_squared**3
    v_7 = potential*v_6
    v_8 = radial_speed*v_7
    v_9 = radial_speed**5
    v_10 = potential*v_9
    v_11 = speed_squared*v_10
    v_12 = potential**3
    v_13 = potential**2
    v_14 = v_13*v_9
    v_15 = radial_speed**3
    v_16 = v_12*v_15
    v_17 = speed_squared*v_12
    v_18 = radial_speed*v_17
    v_19 = nu*v_18
    v_20 = speed_squared**2
    v_21 = v_13*v_20
    v_22 = radial_speed*v_21
    v_23 = potential*v_20
    v_24 = v_15*v_23
    v_25 = nu*v_24
    v_26 = v_13*v_15
    v_27 = speed_squared*v_26
    v_28 = nu*v_27
    v_29 = nu*v_1
    v_30 = radial_speed**6
    v_31 = potential*v_30
    v_32 = nu*v_31
    v_33 = nu*v_7
    v_34 = nu*v_17
    v_35 = radial_speed**4
    v_36 = potential*v_35
    v_37 = speed_squared*v_36
    v_38 = v_13*v_35
    v_39 = radial_speed**2
    v_40 = v_12*v_39
    v_41 = nu*v_37
    v_42 = nu*v_38
    v_43 = nu*v_21
    v_44 = nu*v_40
    v_45 = v_23*v_39
    v_46 = v_13*v_39
    v_47 = speed_squared*v_46
    v_48 = nu*v_45
    v_49 = nu*v_47
    v_50 = radial_speed*v_12
    v_51 = nu*v_10
    v_52 = radial_speed*v_23
    v_53 = potential*v_15
    v_54 = speed_squared*v_53
    v_55 = speed_squared*v_13
    v_56 = radial_speed*v_55
    v_57 = nu*v_52
    v_58 = nu*v_56
    v_59 = nu*v_12
    v_60 = potential*speed_squared
    v_61 = nu*radial_speed*v_13
    v_62 = radial_speed**9
    v_63 = potential**5
    v_64 = radial_speed*v_63
    v_65 = potential*v_62
    v_66 = speed_squared**4
    v_67 = potential*v_66
    v_68 = radial_speed*v_67
    v_69 = speed_squared*v_4
    v_70 = v_0*v_13
    v_71 = nu**2
    v_72 = v_10*v_20
    v_73 = v_20*v_50
    v_74 = nu*v_14
    v_75 = nu*v_16
    v_76 = v_15*v_21
    v_77 = radial_speed**8
    v_78 = v_13*v_6
    v_79 = v_1*v_39
    v_80 = speed_squared*v_38
    v_81 = v_17*v_39
    return (
        (1190700*nu*potential*radial_speed*v_6 + 34054020*nu*potential*speed_squared*v_9 + 382320*nu*radial_speed*v_13*v_20 + 1330560*nu*v_12*v_15 + 6486480*nu*v_13*v_9 + 8108100*potential*v_0 + 4365900*potential*v_15*v_20 + 131760*radial_speed*speed_squared*v_12 + 21120*radial_speed*v_1 + 1330560*speed_squared*v_13*v_15 - 11351340*v_11 - 2162160*v_14 - 443520*v_16 - 395280*v_19 - 127440*v_22 - 13097700*v_25 - 3991680*v_28 - 24324300*v_3 - 63360*v_5 - 396900*v_8, -1184*v_1 - 98496*v_17 + 17064*v_21 + 3552*v_29 - 18378360*v_31 + 55135080*v_32 - 642600*v_33 + 295488*v_34 + 21205800*v_37 + 2910600*v_38 + 876960*v_40 - 63617400*v_41 - 8731800*v_42 - 51192*v_43 - 2630880*v_44 - 5783400*v_45 - 1013040*v_47 + 17350200*v_48 + 3039120*v_49 + 214200*v_7, 2086560*nu*v_26 + 1360800*nu*v_50 + 42865200*nu*v_54 + 15717240*v_10 - 695520*v_26 - 453600*v_50 - 47151720*v_51 + 2381400*v_52 - 14288400*v_54 - 90720*v_56 - 7144200*v_57 + 272160*v_58, 855360*nu*potential*v_20 + 17962560*nu*potential*v_35 + 1179360*nu*v_13*v_39 - 11975040*nu*v_39*v_60 - 336960*nu*v_55 + 3991680*potential*speed_squared*v_39 + 112320*speed_squared*v_13 + 42240*v_12 - 285120*v_23 - 5987520*v_36 - 393120*v_46 - 126720*v_59, 1088640*nu*potential*radial_speed*speed_squared - 2540160*nu*v_53 + 846720*potential*v_15 + 120960*radial_speed*v_13 - 362880*radial_speed*v_60 - 362880*v_61),
        ((17066700/11)*nu*potential*radial_speed*v_66 + 8108100*nu*potential*speed_squared*v_0 + 25798500*nu*potential*v_20*v_9 + (113898864/11)*nu*radial_speed*speed_squared*v_1 + (47970036/11)*nu*radial_speed*v_12*v_20 + 667574460*nu*v_0*v_13 + 296681940*nu*v_13*v_15*v_20 - 410224/11*nu*v_64 - 25061400*nu*v_65 + 267567300*potential*speed_squared*v_0*v_71 + 58344300*potential*v_15*v_6*v_71 + 2500470*potential*v_15*v_6 + 11904165*potential*v_62 + (118351260/11)*radial_speed*v_13*v_6*v_71 + (75102732/11)*radial_speed*v_13*v_6 + (1386672/11)*radial_speed*v_63*v_71 + 1684980*speed_squared*v_12*v_15 + 334722780*speed_squared*v_13*v_71*v_9 + 248407236*speed_squared*v_13*v_9 - 11131560*speed_squared*v_16*v_71 - 12162150*speed_squared*v_2 - 855410220*speed_squared*v_74 - 4580712*speed_squared*v_75 + 8968320*v_1*v_15*v_71 + 13264320*v_1*v_15 + 38227140*v_12*v_71*v_9 + 7040844*v_12*v_9 - 42611520*v_15*v_29 - 14685300*v_15*v_33 - 29943540*v_59*v_9 - 261822060/11*v_6*v_61 - 514304/55*v_64 - 112776300*v_65*v_71 - 47628000/11*v_68*v_71 - 3631635/11*v_68 - 26375472/11*v_69*v_71 - 176659056/55*v_69 - 241326540*v_70*v_71 - 195645240*v_70 - 207419940*v_71*v_72 - 12938292/11*v_71*v_73 - 125188740*v_71*v_76 - 619164*v_72 - 64453536/55*v_73 - 85488048*v_76, 66679200*nu*potential*v_20*v_35 + 169533000*nu*potential*v_77 + 79337232*nu*speed_squared*v_12*v_39 + 1478467080*nu*speed_squared*v_13*v_35 + 60383184*nu*v_1*v_39 - 1432071900*nu*v_13*v_30 + (120100608/11)*nu*v_13*v_6 + (11480192/11)*nu*v_63 - 2734200/11*nu*v_67 + 82447092*potential*speed_squared*v_30 + 292572000*potential*v_20*v_35*v_71 + 2506140*potential*v_39*v_6 + (20336400/11)*potential*v_66*v_71 + (172620/11)*potential*v_66 + 203439600*potential*v_71*v_77 - 59852520*potential*v_77 + (10612752/11)*speed_squared*v_1*v_71 + (91778672/55)*speed_squared*v_1 - 57635024/11*speed_squared*v_29 - 443439360*speed_squared*v_31*v_71 - 216019440*speed_squared*v_32 + (22456008/11)*v_12*v_20*v_71 + (19527480/11)*v_12*v_20 - 36597960*v_12*v_35*v_71 + 28552392*v_12*v_35 + 152369100*v_13*v_20*v_39*v_71 + 101706192*v_13*v_20*v_39 + 539205660*v_13*v_30*v_71 + 418677336*v_13*v_30 - 30674700*v_20*v_36 - 68341320/11*v_20*v_59 - 1587600*v_33*v_39 - 80455896*v_35*v_59 - 351845100*v_39*v_43 - 59875200*v_39*v_7*v_71 - 2560512/11*v_63*v_71 - 17551136/55*v_63 - 54816048/11*v_71*v_78 - 13756752*v_71*v_79 - 598774680*v_71*v_80 - 8483184*v_71*v_81 - 174191436/55*v_78 - 18776256*v_79 - 429133140*v_80 - 24179904*v_81, 310228380*nu*v_11 + 121626360*nu*v_22 + 7049700*nu*v_8 + 271309500*v_11*v_71 - 106053948*v_11 - 453123720*v_14*v_71 - 326768904*v_14 - 10478160*v_16*v_71 - 54828144*v_16 + 15467760*v_18*v_71 + 20791728*v_18 - 68803344*v_19 - 134594460*v_2*v_71 + 81081000*v_2 - 55089720*v_22*v_71 - 35292024*v_22 - 147816900*v_24*v_71 + 36877680*v_24 - 102230100*v_25 + 379905120*v_27*v_71 + 255775968*v_27 - 884187360*v_28 - 244864620*v_3 + 4482240*v_4*v_71 + 5694816*v_4 - 18196800*v_5 + 19145700*v_71*v_8 + 1124996040*v_74 + 172159344*v_75 - 2838780*v_8, 121344*v_1*v_71 + (868224/5)*v_1 - 3225024*v_17*v_71 - 18942144/5*v_17 + 5230656*v_21*v_71 + (15507936/5)*v_21 - 624384*v_29 + 37920960*v_31*v_71 - 43908480*v_31 + 135717120*v_32 - 1382400*v_33 + 12489408*v_34 - 72394560*v_37*v_71 + 50349600*v_37 + 167892480*v_38*v_71 + 106755840*v_38 + 16718400*v_40*v_71 + 26423712*v_40 - 152409600*v_41 - 372703680*v_42 - 10601280*v_43 - 85696704*v_44 + 31026240*v_45*v_71 - 13608000*v_45 - 96675120*v_47*v_71 - 58002480*v_47 + 39916800*v_48 + 202304304*v_49 - 1805760*v_7*v_71 + 496800*v_7, 25326000*nu*potential*speed_squared*v_15 + 10019520*nu*radial_speed*v_12 + 40261536*nu*v_13*v_15 + 1474200*potential*radial_speed*v_20 + 6849360*potential*speed_squared*v_15*v_71 + 8641080*potential*v_9 + 7257600*radial_speed*speed_squared*v_13*v_71 + 3374784*radial_speed*speed_squared*v_13 - 3470040*v_10*v_71 - 22165920*v_26*v_71 - 11182752*v_26 - 2761920*v_50*v_71 - 3032064*v_50 - 27011880*v_51 - 2109240*v_52*v_71 - 8240400*v_54 - 4422600*v_57 - 12047616*v_58),
    )

def M4_10(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**5
    v_1 = nu*v_0
    v_2 = radial_speed**8
    v_3 = potential*v_2
    v_4 = speed_squared**4
    v_5 = potential*v_4
    v_6 = potential**4
    v_7 = speed_squared*v_6
    v_8 = nu*v_3
    v_9 = nu*v_5
    v_10 = nu*v_7
    v_11 = radial_speed**6
    v_12 = potential*v_11
    v_13 = speed_squared*v_12
    v_14 = potential**2
    v_15 = v_11*v_14
    v_16 = speed_squared**3
    v_17 = v_14*v_16
    v_18 = potential**3
    v_19 = radial_speed**4
    v_20 = v_18*v_19
    v_21 = speed_squared**2
    v_22 = v_18*v_21
    v_23 = radial_speed**2
    v_24 = v_23*v_6
    v_25 = nu*v_13
    v_26 = nu*v_15
    v_27 = nu*v_17
    v_28 = nu*v_20
    v_29 = nu*v_22
    v_30 = nu*v_24
    v_31 = potential*v_16
    v_32 = v_23*v_31
    v_33 = potential*v_19
    v_34 = v_21*v_33
    v_35 = v_14*v_19
    v_36 = speed_squared*v_35
    v_37 = speed_squared*v_18
    v_38 = v_23*v_37
    v_39 = nu*v_32
    v_40 = v_14*v_21
    v_41 = v_23*v_40
    v_42 = nu*v_41
    v_43 = radial_speed**7
    v_44 = potential*v_43
    v_45 = radial_speed*v_6
    v_46 = nu*v_44
    v_47 = radial_speed*v_31
    v_48 = radial_speed**5
    v_49 = potential*v_48
    v_50 = speed_squared*v_49
    v_51 = radial_speed*v_37
    v_52 = v_14*v_48
    v_53 = radial_speed**3
    v_54 = v_18*v_53
    v_55 = nu*v_51
    v_56 = nu*v_52
    v_57 = nu*v_54
    v_58 = potential*v_21
    v_59 = v_53*v_58
    v_60 = radial_speed*v_40
    v_61 = v_14*v_53
    v_62 = speed_squared*v_61
    v_63 = nu*v_59
    v_64 = nu*v_62
    v_65 = nu*v_6
    v_66 = nu*v_31
    v_67 = speed_squared*v_33
    v_68 = nu*v_67
    v_69 = v_18*v_23
    v_70 = nu*v_69
    v_71 = v_23*v_58
    v_72 = v_14*v_23
    v_73 = speed_squared*v_72
    v_74 = nu*v_73
    v_75 = radial_speed*v_18
    v_76 = nu*v_49
    v_77 = radial_speed*v_58
    v_78 = potential*speed_squared
    v_79 = v_53*v_78
    v_80 = speed_squared*v_14
    v_81 = radial_speed*v_80
    v_82 = nu*v_18
    v_83 = v_23*v_78
    v_84 = potential**6
    v_85 = radial_speed**10
    v_86 = speed_squared**5
    v_87 = potential*v_86
    v_88 = nu**2
    v_89 = v_16*v_18
    v_90 = v_19*v_6
    v_91 = v_21*v_6
    v_92 = v_0*v_23
    v_93 = v_19*v_31
    v_94 = speed_squared*v_15
    v_95 = speed_squared*v_20
    v_96 = nu*v_12
    v_97 = v_17*v_23
    v_98 = nu*v_35
    v_99 = potential*radial_speed**9
    v_100 = radial_speed*v_0
    v_101 = radial_speed*v_5
    v_102 = speed_squared*v_44
    v_103 = radial_speed*v_7
    v_104 = v_14*v_43
    v_105 = v_18*v_48
    v_106 = v_53*v_6
    v_107 = v_31*v_53
    v_108 = v_21*v_49
    v_109 = radial_speed*v_17
    v_110 = speed_squared*v_52
    v_111 = radial_speed*v_22
    v_112 = speed_squared*v_54
    v_113 = v_40*v_53
    v_114 = nu*v_40
    return (
        (340540200*nu*v_34 + 34054020*nu*v_36 + 16536960*nu*v_38 - 19936*v_0 + 59808*v_1 + 36432*v_10 + 227026800*v_13 + 18918900*v_15 + 55260*v_17 + 11891880*v_20 + 242136*v_22 - 105600*v_24 - 681080400*v_25 - 56756700*v_26 - 165780*v_27 - 35675640*v_28 - 726408*v_29 - 137837700*v_3 + 316800*v_30 + 17463600*v_32 - 113513400*v_34 - 11351340*v_36 - 5512320*v_38 - 52390800*v_39 + 588060*v_41 - 1764180*v_42 - 396900*v_5 - 12144*v_7 + 413513100*v_8 + 1190700*v_9, 1653120*nu*v_45 + 45246600*nu*v_47 + 1294052760*nu*v_50 - 8436960*nu*v_60 + 308107800*v_44 - 551040*v_45 - 924323400*v_46 - 15082200*v_47 - 431350920*v_50 + 5503680*v_51 - 12972960*v_52 - 21399840*v_54 - 16511040*v_55 + 38918880*v_56 + 64199520*v_57 + 165904200*v_59 + 2812320*v_60 - 3991680*v_62 - 497712600*v_63 + 11975040*v_64, 778377600*nu*potential*v_11 + 244944000*nu*potential*v_21*v_23 + 2985984*nu*speed_squared*v_18 + 44906400*nu*v_14*v_19 + 4696704*nu*v_14*v_21 + 299376000*potential*speed_squared*v_19 + 3024000*potential*v_16 + 17146080*speed_squared*v_14*v_23 - 259459200*v_12 + 11067840*v_18*v_23 - 14968800*v_35 - 995328*v_37 - 1565568*v_40 + 323328*v_6 - 969984*v_65 - 9072000*v_66 - 898128000*v_68 - 33203520*v_70 - 81648000*v_71 - 51438240*v_74, -45360000*nu*v_61 + 3628800*nu*v_75 - 44226000*nu*v_77 + 265356000*nu*v_79 + 21772800*nu*v_81 + 97297200*v_49 + 15120000*v_61 - 1209600*v_75 - 291891600*v_76 + 14742000*v_77 - 88452000*v_79 - 7257600*v_81, 40824000*nu*v_33 + 1944000*nu*v_58 + 9525600*nu*v_72 - 1788480*nu*v_80 - 27216000*nu*v_83 - 78720*v_18 - 13608000*v_33 - 648000*v_58 - 3175200*v_72 + 596160*v_80 + 236160*v_82 + 9072000*v_83),
        (319901400*nu*potential*v_16*v_19 + 476166600*nu*potential*v_85 + (17066700/11)*nu*potential*v_86 + 19500953850*nu*speed_squared*v_11*v_14 + 1622286360*nu*speed_squared*v_18*v_19 + 48936912*nu*v_0*v_23 + 1247523390*nu*v_14*v_16*v_23 - 12747617190*nu*v_14*v_2 - 25104960*nu*v_14*v_4 + (209788488/11)*nu*v_16*v_18 + 991852860*nu*v_19*v_6 + (146411508/11)*nu*v_21*v_6 - 13262928/11*nu*v_84 + 313894035*potential*speed_squared*v_2 + 4984270200*potential*v_11*v_21*v_88 + 222660900*potential*v_23*v_4*v_88 + 11133045*potential*v_23*v_4 + 2142749700*potential*v_85*v_88 - 226179135*potential*v_85 + (16927632/11)*speed_squared*v_0*v_88 + (18117536/11)*speed_squared*v_0 - 60333104/11*speed_squared*v_1 + 92754432*speed_squared*v_23*v_6*v_88 + (601099668/5)*speed_squared*v_23*v_6 - 5563630800*speed_squared*v_3*v_88 - 386008320*speed_squared*v_30 - 363390300*speed_squared*v_8 - 304569720*v_11*v_18*v_88 + 353789964*v_11*v_18 - 1034352720*v_11*v_82 - 75847590*v_12*v_21 + 3819102210*v_14*v_19*v_21*v_88 + 2597969052*v_14*v_19*v_21 + 4890289950*v_14*v_2*v_88 + 3725680455*v_14*v_2 + 11595960*v_14*v_4*v_88 + 7324677*v_14*v_4 + 129833928*v_18*v_21*v_23*v_88 + (743980788/5)*v_18*v_21*v_23 - 330220800*v_21*v_96 - 8958617010*v_21*v_98 - 506396448*v_23*v_29 - 61122600*v_23*v_9 - 141936/11*v_84*v_88 + (4490272/11)*v_84 - 47628000/11*v_87*v_88 - 3631635/11*v_87 - 75342528/11*v_88*v_89 - 251461260*v_88*v_90 - 25315236/11*v_88*v_91 - 9066096*v_88*v_92 - 1795575600*v_88*v_93 - 7898984730*v_88*v_94 - 125796240*v_88*v_95 - 556647390*v_88*v_97 - 59979816/11*v_89 - 305634252*v_90 - 47191032/11*v_91 - 75641568/5*v_92 - 35601930*v_93 - 5672381022*v_94 - 501520248*v_95 - 361806858*v_97, 26895395520*nu*v_104 - 2982306600*nu*v_99 - 1035001536/11*radial_speed*v_1 + (2798089728/11)*radial_speed*v_10 - 10318086720/11*radial_speed*v_27 + (7627191120/11)*radial_speed*v_29 + (57947400/11)*radial_speed*v_9 + 4628988000*speed_squared*v_46 - 34332167520*speed_squared*v_56 - 4373067744*speed_squared*v_57 + (178686912/11)*v_100*v_88 + (1624188288/55)*v_100 - 1690794000/11*v_101*v_88 + (39054960/11)*v_101 + 9349376400*v_102*v_88 - 1764175140*v_102 - 592975872/11*v_103*v_88 - 4462599168/55*v_103 - 10672028640*v_104*v_88 - 7844248440*v_104 - 160710480*v_105*v_88 - 1487866752*v_105 + 376292160*v_106*v_88 + 403156032*v_106 + 2062292400*v_107*v_88 - 140264460*v_107 - 7293751920*v_108*v_88 + 890976996*v_108 + (4659642720/11)*v_109*v_88 + (3018947544/11)*v_109 + 14318519040*v_110*v_88 + 9983867544*v_110 - 2138564592/11*v_111*v_88 - 11329730928/55*v_111 + 799761600*v_112*v_88 + 1337409216*v_112 - 5159738880*v_113*v_88 - 3440100456*v_113 + 11828501280*v_114*v_53 - 2059752240*v_21*v_76 + 4645406160*v_48*v_82 - 1315090752*v_53*v_65 + 225439200*v_53*v_66 - 3909578400*v_88*v_99 + 1065109500*v_99, 2875710600*nu*potential*v_19*v_21 + 4181568300*nu*potential*v_2 + (69344100/11)*nu*potential*v_4 + 21353853420*nu*speed_squared*v_14*v_19 + 3290835600*nu*speed_squared*v_18*v_23 + (291166848/11)*nu*v_0 + (1666264284/11)*nu*v_14*v_16 + 330764400*nu*v_23*v_6 + 2193609600*potential*speed_squared*v_11 + 143700480*potential*v_16*v_23 + 3860249400*potential*v_19*v_21*v_88 + 2629235700*potential*v_2*v_88 + (271611900/11)*potential*v_4*v_88 + (142247808/55)*speed_squared*v_6 - 39416448/11*v_0*v_88 - 93286656/11*v_0 - 55469952/11*v_10 + 8763041700*v_11*v_14*v_88 + 6047145720*v_11*v_14 - 5799502800*v_13*v_88 + 2284088220*v_14*v_21*v_23*v_88 + 1460634120*v_14*v_21*v_23 - 770369724/11*v_17*v_88 - 2473406928/55*v_17 + 830919600*v_18*v_19*v_88 + 1714725072*v_18*v_19 + (594547776/11)*v_18*v_21*v_88 + (3187942272/55)*v_18*v_21 - 130723056*v_24*v_88 - 100269360*v_24 - 6395079600*v_25 - 20851935300*v_26 - 5494886640*v_28 - 2117772864/11*v_29 - 1395772560*v_3 - 795387600*v_32*v_88 - 1027948320*v_34 - 9384451020*v_36*v_88 - 6190967376*v_36 - 763029072*v_38*v_88 - 1001710800*v_38 - 374900400*v_39 - 5010807420*v_42 - 30708720/11*v_5 - 31189632/11*v_7*v_88, 103609800*nu*potential*radial_speed*v_16 + 3111265080*nu*potential*speed_squared*v_48 + 706764528*nu*radial_speed*v_14*v_21 + 75190272*nu*radial_speed*v_6 + 6888907440*nu*v_14*v_48 + 2365342560*nu*v_18*v_53 + 112984200*potential*radial_speed*v_16*v_88 + 1566484920*potential*speed_squared*v_48*v_88 + 397625760*potential*v_21*v_53 + 732972240*potential*v_43 + 207116352*radial_speed*speed_squared*v_18*v_88 + (1212579072/5)*radial_speed*speed_squared*v_18 + 2566378080*speed_squared*v_14*v_53*v_88 + 1528942176*speed_squared*v_14*v_53 - 762161400*v_44*v_88 - 6961152*v_45*v_88 - 116466432/5*v_45 - 2254051800*v_46 - 36371160*v_47 - 1029404376*v_50 - 3184680240*v_52*v_88 - 1974071088*v_52 - 530379360*v_54*v_88 - 724786272*v_54 - 797193792*v_55 - 864448200*v_59*v_88 - 351608688*v_60*v_88 - 1032190128/5*v_60 - 1173349800*v_63 - 5316662880*v_64, 38185344*nu*v_37 + 146853000*nu*v_71 - 18226296*v_114 + 76091400*v_12*v_88 - 138960360*v_12 - 3915000*v_31*v_88 + 1971000*v_31 + 420600600*v_35*v_88 + 215566920*v_35 - 9978624*v_37*v_88 - 58838784/5*v_37 + 11331576*v_40*v_88 + (26825256/5)*v_40 + 2157504*v_6*v_88 + (18447744/5)*v_6 - 11853504*v_65 - 5805000*v_66 - 151389000*v_67*v_88 + 167718600*v_67 - 515403000*v_68 + 85756320*v_69*v_88 + 90187776*v_69 - 298991520*v_70 + 66339000*v_71*v_88 - 48648600*v_71 - 230623200*v_73*v_88 - 111699648*v_73 + 396200160*v_74 + 432847800*v_96 - 771168600*v_98),
    )

def S3_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = nu**2
    v_1 = (10/9)*radial_speed
    return (
        (1 - 3*nu, 0, 0),
        (-16/9*nu*potential - 77/18*nu*speed_squared - 86/9*potential*v_0 + (14/9)*potential + (185/18)*speed_squared*v_0 + (41/90)*speed_squared, -nu*v_1 + (2/9)*radial_speed + v_0*v_1, -7/9*nu + (7/9)*v_0 + 7/45),
    )

def S3_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*radial_speed
    v_1 = nu**2
    v_2 = (8/3)*radial_speed
    return (
        (0, 2 - 6*nu, 0),
        (-23/9*nu*v_0 + (59/45)*potential*radial_speed - 55/9*v_0*v_1, -8/9*nu*potential - 29/3*nu*speed_squared - 196/9*potential*v_1 + (116/45)*potential + (65/3)*speed_squared*v_1 + (17/15)*speed_squared, -nu*v_2 + (8/15)*radial_speed + v_1*v_2),
    )

def S3_7(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = radial_speed**5
    v_1 = potential*v_0
    v_2 = potential**3
    v_3 = radial_speed*v_2
    v_4 = nu*v_1
    v_5 = nu*v_3
    v_6 = speed_squared**2
    v_7 = potential*v_6
    v_8 = radial_speed*v_7
    v_9 = radial_speed**3
    v_10 = potential*v_9
    v_11 = speed_squared*v_10
    v_12 = potential**2
    v_13 = speed_squared*v_12
    v_14 = radial_speed*v_13
    v_15 = v_12*v_9
    v_16 = nu*v_8
    v_17 = nu*v_15
    v_18 = nu*v_2
    v_19 = radial_speed**4
    v_20 = potential*v_19
    v_21 = nu*v_20
    v_22 = nu*v_7
    v_23 = radial_speed**2
    v_24 = potential*speed_squared
    v_25 = v_23*v_24
    v_26 = v_12*v_23
    v_27 = nu*v_26
    v_28 = radial_speed*v_12
    v_29 = radial_speed**7
    v_30 = potential**4
    v_31 = radial_speed*v_30
    v_32 = potential*v_29
    v_33 = speed_squared**3
    v_34 = potential*v_33
    v_35 = v_0*v_12
    v_36 = v_2*v_9
    v_37 = nu**2
    v_38 = v_28*v_6
    v_39 = potential*radial_speed**6
    v_40 = speed_squared*v_2
    v_41 = speed_squared*v_20
    v_42 = v_12*v_19
    v_43 = v_12*v_6
    v_44 = v_2*v_23
    v_45 = v_23*v_7
    v_46 = speed_squared*v_26
    return (
        (56700*nu*v_11 + 6048*nu*v_14 + 20790*v_1 - 18900*v_11 - 2016*v_14 + 5040*v_15 - 9450*v_16 - 15120*v_17 - 168*v_3 - 62370*v_4 + 504*v_5 + 3150*v_8, -3384*nu*v_13 - 45360*nu*v_25 + 1128*v_13 + 528*v_18 - 176*v_2 - 22680*v_20 + 68040*v_21 + 3240*v_22 + 15120*v_25 - 6720*v_26 + 20160*v_27 - 1080*v_7, 7560*nu*potential*radial_speed*speed_squared - 17640*nu*v_10 - 5040*nu*v_28 + 5880*potential*v_9 + 1680*radial_speed*v_12 - 2520*radial_speed*v_24),
        (22400*nu*potential*radial_speed*v_33 + 665280*nu*potential*speed_squared*v_0 + 93000*nu*radial_speed*v_12*v_6 + (161456/9)*nu*radial_speed*v_30 + 905160*nu*v_0*v_12 + 433888*nu*v_2*v_9 - 480480*nu*v_32 + 44800*potential*radial_speed*v_33*v_37 + 748440*potential*speed_squared*v_0*v_37 + 177177*potential*v_29 + 100485*potential*v_6*v_9 + 44844*radial_speed*speed_squared*v_2*v_37 + (210552/5)*radial_speed*speed_squared*v_2 - 9520*radial_speed*v_34 - 253638*speed_squared*v_1 + 586600*speed_squared*v_12*v_37*v_9 + 185204*speed_squared*v_12*v_9 - 700120*speed_squared*v_17 - 139500*speed_squared*v_5 - 252000*v_22*v_9 - 16496/9*v_31*v_37 - 250808/45*v_31 - 420420*v_32*v_37 - 703920*v_35*v_37 - 238650*v_35 - 126952*v_36*v_37 - 131096*v_36 - 86160*v_37*v_38 - 371700*v_37*v_7*v_9 - 124698/5*v_38, -174160/9*nu*v_30 - 10450*nu*v_34 + 759990*nu*v_39 - 683890*nu*v_42 - 14046*nu*v_43 + (153008/3)*speed_squared*v_18 - 910350*speed_squared*v_21 + 340092*speed_squared*v_27 - 399888*v_18*v_23 + 261450*v_22*v_23 + (31264/9)*v_30*v_37 + (272008/45)*v_30 - 12890*v_34*v_37 + 4070*v_34 + 418110*v_37*v_39 - 53792/3*v_37*v_40 - 650790*v_37*v_41 + 740950*v_37*v_42 + 25410*v_37*v_43 + 149328*v_37*v_44 + 243810*v_37*v_45 - 436116*v_37*v_46 - 268422*v_39 - 232736/15*v_40 + 329490*v_41 + 163190*v_42 + (16098/5)*v_43 + 118440*v_44 - 97650*v_45 - 79812*v_46, 300300*nu*potential*speed_squared*v_9 + 9696*nu*radial_speed*speed_squared*v_12 + (142160/3)*nu*radial_speed*v_2 + 39704*nu*v_12*v_9 + 20250*potential*radial_speed*v_6 + 128940*potential*speed_squared*v_37*v_9 + 102438*potential*v_0 + 61200*radial_speed*speed_squared*v_12*v_37 - 96390*v_1*v_37 - 104160*v_11 + 896*v_12*v_9 - 7080*v_14 - 174440*v_15*v_37 - 57150*v_16 - 86720/3*v_3*v_37 - 40024/3*v_3 - 32310*v_37*v_8 - 300510*v_4),
    )

def S3_8(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**4
    v_1 = nu*v_0
    v_2 = radial_speed**6
    v_3 = potential*v_2
    v_4 = speed_squared**3
    v_5 = potential**3
    v_6 = potential*v_4
    v_7 = nu*v_6
    v_8 = speed_squared*v_5
    v_9 = nu*v_8
    v_10 = radial_speed**4
    v_11 = potential**2
    v_12 = v_10*v_11
    v_13 = speed_squared**2
    v_14 = v_11*v_13
    v_15 = radial_speed**2
    v_16 = v_15*v_5
    v_17 = potential*v_10
    v_18 = speed_squared*v_17
    v_19 = nu*v_18
    v_20 = potential*v_13
    v_21 = v_15*v_20
    v_22 = v_11*v_15
    v_23 = speed_squared*v_22
    v_24 = nu*v_23
    v_25 = radial_speed**5
    v_26 = potential*v_25
    v_27 = radial_speed**3
    v_28 = potential*speed_squared
    v_29 = speed_squared*v_11
    v_30 = nu*v_11*v_27
    v_31 = nu*v_5
    v_32 = nu*v_17
    v_33 = nu*v_20
    v_34 = v_15*v_28
    v_35 = potential**5
    v_36 = potential*radial_speed**8
    v_37 = potential*speed_squared**4
    v_38 = speed_squared*v_0
    v_39 = speed_squared*v_3
    v_40 = nu**2
    v_41 = v_11*v_2
    v_42 = v_11*v_4
    v_43 = v_10*v_5
    v_44 = v_13*v_5
    v_45 = v_0*v_15
    v_46 = nu*v_3
    v_47 = v_15*v_6
    v_48 = v_13*v_17
    v_49 = speed_squared*v_12
    v_50 = speed_squared*v_16
    v_51 = nu*v_12
    v_52 = nu*v_16
    v_53 = v_14*v_15
    v_54 = nu*v_14
    v_55 = radial_speed**7
    v_56 = radial_speed*v_0
    v_57 = potential*v_55
    v_58 = v_11*v_25
    v_59 = v_27*v_5
    v_60 = radial_speed*v_14
    return (
        (255150*nu*potential*v_13*v_15 + 810810*nu*potential*v_2 + 311850*nu*v_10*v_11 + 12258*nu*v_11*v_13 + 7560*nu*v_15*v_5 + 311850*potential*speed_squared*v_10 + 3150*potential*v_4 + 64260*speed_squared*v_11*v_15 + 720*speed_squared*v_5 + 344*v_0 - 1032*v_1 - 103950*v_12 - 4086*v_14 - 2520*v_16 - 935550*v_19 - 85050*v_21 - 192780*v_24 - 270270*v_3 - 9450*v_7 - 2160*v_9, 793800*nu*potential*speed_squared*v_27 + 142128*nu*radial_speed*speed_squared*v_11 - 132300*nu*radial_speed*v_20 - 27216*nu*radial_speed*v_5 - 873180*nu*v_26 + 44100*potential*radial_speed*v_13 + 291060*potential*v_25 - 47376*radial_speed*v_29 + 9072*radial_speed*v_5 + 126000*v_11*v_27 - 264600*v_27*v_28 - 378000*v_30, 98280*nu*v_22 - 15984*nu*v_29 - 151200*nu*v_34 - 75600*v_17 - 3600*v_20 - 32760*v_22 + 5328*v_29 + 5568*v_31 + 226800*v_32 + 10800*v_33 + 50400*v_34 - 1856*v_5),
        ((43664/9)*nu*v_35 + 7207200*nu*v_36 + 22400*nu*v_37 - 13080585*nu*v_41 + 81050*nu*v_42 + (1037852/9)*speed_squared*v_1 - 12012000*speed_squared*v_46 + 13063320*speed_squared*v_51 + 4625796*speed_squared*v_52 - 2632628/3*v_1*v_15 - 8792602*v_10*v_31 - 239154*v_13*v_31 + 6098400*v_13*v_32 - 2931705*v_15*v_54 - 957600*v_15*v_7 + (3808/9)*v_35*v_40 - 16624/9*v_35 + 6306300*v_36*v_40 - 2657655*v_36 + 44800*v_37*v_40 - 9520*v_37 - 238628/9*v_38*v_40 - 1591928/45*v_38 - 12672660*v_39*v_40 + 4537533*v_39 + 11435655*v_40*v_41 - 99440*v_40*v_42 + 3096310*v_40*v_43 + 85182*v_40*v_44 + (411476/3)*v_40*v_45 - 1518300*v_40*v_47 + 7830900*v_40*v_48 - 12322170*v_40*v_49 - 1684380*v_40*v_50 + 3067155*v_40*v_53 + 3375519*v_41 - 107798/5*v_42 + 2618420*v_43 + (364992/5)*v_44 + (820912/3)*v_45 + 387135*v_47 - 2373525*v_48 - 3376008*v_49 - 1385088*v_50 + 762903*v_53, 640850*nu*potential*radial_speed*v_4 + 15904350*nu*potential*speed_squared*v_25 + (8240000/9)*nu*radial_speed*v_0 + 723372*nu*radial_speed*v_11*v_13 + 9710820*nu*v_11*v_25 + 8094296*nu*v_27*v_5 - 10840830*nu*v_57 + 667450*potential*radial_speed*v_4*v_40 + 11164230*potential*speed_squared*v_25*v_40 + 2397780*potential*v_13*v_27 + 3843840*potential*v_55 + 1029288*radial_speed*speed_squared*v_40*v_5 + 731040*radial_speed*speed_squared*v_5 - 242830*radial_speed*v_6 - 2453160*radial_speed*v_9 + 9880080*speed_squared*v_11*v_27*v_40 + 1513848*speed_squared*v_11*v_27 - 5742198*speed_squared*v_26 - 6780480*speed_squared*v_30 - 5540850*v_20*v_27*v_40 - 6498450*v_27*v_33 - 1786976/9*v_40*v_56 - 6276270*v_40*v_57 - 11910780*v_40*v_58 - 3472952*v_40*v_59 - 1444452*v_40*v_60 - 2551168/9*v_56 - 2233224*v_58 - 2362360*v_59 - 151680*v_60, 1562400*nu*v_21 + (200704/9)*v_0*v_40 + (1174768/45)*v_0 - 751840/9*v_1 + 2864400*v_12*v_40 - 8520*v_12 + 96240*v_14*v_40 - 107952/5*v_14 + 767568*v_16*v_40 + 327264*v_16 - 2293200*v_18*v_40 + 1779120*v_18 - 5115600*v_19 + 856800*v_21*v_40 - 551880*v_21 - 1672596*v_23*v_40 + 137916*v_23 - 82764*v_24 + 1478400*v_3*v_40 - 1395240*v_3 - 45200*v_40*v_6 - 233392/3*v_40*v_8 + 4065600*v_46 - 654000*v_51 - 1182432*v_52 + 52800*v_54 + 24320*v_6 - 67600*v_7 - 503056/15*v_8 + (341680/3)*v_9),
    )

def M5_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    return (
        (1 - 2*nu, 0, 0, 0, 0, 0),
    )

def M5_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    return (
        (0, 5 - 10*nu, 0, 0, 0, 0),
    )

def M5_11(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = radial_speed**9
    v_1 = potential**5
    v_2 = speed_squared**4
    v_3 = radial_speed**7
    v_4 = potential*v_3
    v_5 = potential**4
    v_6 = speed_squared*v_5
    v_7 = potential**2
    v_8 = potential**3
    v_9 = radial_speed**5
    v_10 = radial_speed**3
    v_11 = potential*v_2
    v_12 = speed_squared**3
    v_13 = potential*v_12
    v_14 = speed_squared**2
    v_15 = v_14*v_8
    v_16 = potential*v_9
    v_17 = v_12*v_7
    v_18 = v_7*v_9
    v_19 = v_10*v_8
    v_20 = v_14*v_7
    v_21 = potential*radial_speed**8
    v_22 = radial_speed**6
    v_23 = potential*v_22
    v_24 = speed_squared*v_23
    v_25 = v_22*v_7
    v_26 = radial_speed**4
    v_27 = v_26*v_8
    v_28 = radial_speed**2
    v_29 = v_28*v_5
    v_30 = v_13*v_28
    v_31 = potential*v_26
    v_32 = v_14*v_31
    v_33 = v_26*v_7
    v_34 = speed_squared*v_33
    v_35 = speed_squared*v_8
    v_36 = v_28*v_35
    v_37 = v_20*v_28
    v_38 = potential*v_14
    v_39 = v_10*v_7
    v_40 = v_28*v_7
    v_41 = radial_speed*v_8
    v_42 = radial_speed*v_38
    v_43 = potential*speed_squared
    v_44 = v_10*v_43
    v_45 = speed_squared*v_7
    v_46 = radial_speed*v_45
    return (
        (12405393000*nu*potential*speed_squared*v_3 - 6547290750*nu*potential*v_0 + 1702701000*nu*potential*v_10*v_12 + 16283520*nu*radial_speed*speed_squared*v_5 - 2185920*nu*radial_speed*v_1 - 98232750*nu*radial_speed*v_11 + 43290720*nu*radial_speed*v_14*v_8 - 46926000*nu*radial_speed*v_17 - 2951348400*nu*speed_squared*v_18 - 329729400*nu*speed_squared*v_19 + 810810000*nu*v_10*v_14*v_7 - 85285200*nu*v_10*v_5 - 7662154500*nu*v_14*v_16 + 2756754000*nu*v_3*v_7 + 416215800*nu*v_8*v_9 + 49116375*potential*radial_speed*v_2 + 3273645375*potential*v_0 + 3831077250*potential*v_14*v_9 + 1092960*radial_speed*v_1 + 23463000*radial_speed*v_12*v_7 - 21645360*radial_speed*v_15 - 8141760*radial_speed*v_6 + 164864700*speed_squared*v_10*v_8 - 6202696500*speed_squared*v_4 + 1475674200*speed_squared*v_7*v_9 - 851350500*v_10*v_13 - 405405000*v_10*v_20 + 42642600*v_10*v_5 - 1378377000*v_3*v_7 - 208107900*v_8*v_9, 2624320*nu*v_1 + 52589250*nu*v_11 - 32706720*nu*v_15 + 13816800*nu*v_17 + 18263495250*nu*v_21 - 30081051000*nu*v_24 - 5864859000*nu*v_25 - 1345944600*nu*v_27 + 95884800*nu*v_29 - 2313927000*nu*v_30 + 15040525500*nu*v_32 + 4767562800*nu*v_34 + 681615000*nu*v_36 - 805642200*nu*v_37 - 5473920*nu*v_6 - 1312160*v_1 - 26294625*v_11 + 16353360*v_15 - 6908400*v_17 - 9131747625*v_21 + 15040525500*v_24 + 2932429500*v_25 + 672972300*v_27 - 47942400*v_29 + 1156963500*v_30 - 7520262750*v_32 - 2383781400*v_34 - 340807500*v_36 + 402821100*v_37 + 2736960*v_6, 1004157000*nu*potential*radial_speed*v_12 + 28718890200*nu*potential*speed_squared*v_9 + 151826400*nu*radial_speed*v_14*v_7 - 401068800*nu*radial_speed*v_35 - 8448000*nu*radial_speed*v_5 - 2325153600*nu*speed_squared*v_39 - 11045727000*nu*v_10*v_38 + 1434787200*nu*v_10*v_8 - 20513493000*nu*v_4 + 4345941600*nu*v_7*v_9 + 5522863500*potential*v_10*v_14 + 10256746500*potential*v_3 + 200534400*radial_speed*speed_squared*v_8 - 502078500*radial_speed*v_13 - 75913200*radial_speed*v_20 + 4224000*radial_speed*v_5 + 1162576800*speed_squared*v_10*v_7 - 14359445100*speed_squared*v_16 - 2172970800*v_18 - 717393600*v_19, 3648645000*nu*potential*v_14*v_28 + 11594583000*nu*potential*v_22 + 159667200*nu*speed_squared*v_28*v_7 - 13378365000*nu*speed_squared*v_31 + 61966080*nu*speed_squared*v_8 - 135135000*nu*v_13 + 21098880*nu*v_14*v_7 - 602078400*nu*v_28*v_8 - 1097712000*nu*v_33 - 8743680*nu*v_5 + 6689182500*potential*speed_squared*v_26 + 67567500*potential*v_12 - 79833600*speed_squared*v_40 - 10549440*v_20 - 5797291500*v_23 + 548856000*v_26*v_7 - 1824322500*v_28*v_38 + 301039200*v_28*v_8 - 30983040*v_35 + 4371840*v_5, -3293136000*nu*v_16 - 83160000*nu*v_39 + 79833600*nu*v_41 - 498960000*nu*v_42 + 2993760000*nu*v_44 + 109771200*nu*v_46 + 1646568000*v_16 + 41580000*v_39 - 39916800*v_41 + 249480000*v_42 - 1496880000*v_44 - 54885600*v_46, 17820000*nu*potential*v_14 + 374220000*nu*potential*v_26 - 249480000*nu*v_28*v_43 + 49896000*nu*v_28*v_7 - 11404800*nu*v_45 - 422400*nu*v_8 + 124740000*potential*speed_squared*v_28 + 5702400*speed_squared*v_7 - 187110000*v_31 - 8910000*v_38 - 24948000*v_40 + 211200*v_8),
    )

def M5_12(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**6
    v_1 = radial_speed**10
    v_2 = speed_squared**5
    v_3 = potential**5
    v_4 = radial_speed**8
    v_5 = potential**2
    v_6 = speed_squared**4
    v_7 = potential**3
    v_8 = radial_speed**6
    v_9 = speed_squared**3
    v_10 = potential**4
    v_11 = radial_speed**4
    v_12 = speed_squared**2
    v_13 = radial_speed**2
    v_14 = potential*v_4
    v_15 = potential*v_6
    v_16 = potential*v_8
    v_17 = v_5*v_8
    v_18 = v_11*v_7
    v_19 = potential*v_9
    v_20 = speed_squared*v_10
    v_21 = v_5*v_9
    v_22 = v_11*v_5
    v_23 = v_12*v_7
    v_24 = radial_speed**9
    v_25 = radial_speed**7
    v_26 = potential*v_25
    v_27 = radial_speed**5
    v_28 = radial_speed**3
    v_29 = potential*v_27
    v_30 = v_27*v_5
    v_31 = v_28*v_7
    v_32 = v_12*v_5
    v_33 = speed_squared*v_16
    v_34 = v_10*v_13
    v_35 = v_13*v_19
    v_36 = potential*v_12
    v_37 = v_11*v_36
    v_38 = speed_squared*v_22
    v_39 = speed_squared*v_7
    v_40 = v_13*v_39
    v_41 = v_13*v_32
    v_42 = radial_speed*v_10
    v_43 = radial_speed*v_19
    v_44 = speed_squared*v_29
    v_45 = radial_speed*v_39
    v_46 = v_28*v_36
    v_47 = radial_speed*v_32
    v_48 = v_28*v_5
    v_49 = speed_squared*v_48
    v_50 = potential*speed_squared
    v_51 = speed_squared*v_5
    v_52 = radial_speed*v_7
    v_53 = radial_speed*v_36
    v_54 = v_28*v_50
    v_55 = radial_speed*v_51
    return (
        (137493105750*nu*potential*v_1 + 217094377500*nu*potential*v_12*v_8 + 6385128750*nu*potential*v_13*v_6 - 98232750*nu*potential*v_2 + 14432418000*nu*speed_squared*v_11*v_7 - 294628083750*nu*speed_squared*v_14 - 12995520*nu*speed_squared*v_3 + 46313467200*nu*speed_squared*v_5*v_8 - 438400*nu*v_0 + 1459458000*nu*v_10*v_11 + 5699520*nu*v_10*v_12 - 63851287500*nu*v_11*v_19 - 14675661000*nu*v_12*v_22 - 381981600*nu*v_13*v_20 - 2983780800*nu*v_13*v_23 + 164564400*nu*v_13*v_3 + 1081080000*nu*v_13*v_5*v_9 - 39283744500*nu*v_4*v_5 - 1282500*nu*v_5*v_6 - 15437822400*nu*v_7*v_8 + 76399920*nu*v_7*v_9 + 147314041875*potential*speed_squared*v_4 - 68746552875*potential*v_1 + 31925643750*potential*v_11*v_9 + 49116375*potential*v_2 + 190990800*speed_squared*v_10*v_13 - 23156733600*speed_squared*v_17 - 7216209000*speed_squared*v_18 + 6497760*speed_squared*v_3 + 219200*v_0 - 729729000*v_10*v_11 - 2849760*v_10*v_12 + 7337830500*v_11*v_12*v_5 + 1491890400*v_12*v_13*v_7 - 108547188750*v_12*v_16 - 3192564375*v_13*v_15 - 540540000*v_13*v_21 - 82282200*v_13*v_3 + 19641872250*v_4*v_5 + 641250*v_5*v_6 + 7718911200*v_7*v_8 - 38199960*v_7*v_9, 719512794000*nu*potential*speed_squared*v_25 - 379742863500*nu*potential*v_24 + 98756658000*nu*potential*v_28*v_9 + 3229601760*nu*radial_speed*v_12*v_7 - 5697499500*nu*radial_speed*v_15 - 80443440*nu*radial_speed*v_20 - 214220160*nu*radial_speed*v_3 + 187110000*nu*radial_speed*v_5*v_9 - 63340477200*nu*speed_squared*v_30 - 28454025600*nu*speed_squared*v_31 - 809608800*nu*v_10*v_28 + 10216206000*nu*v_12*v_28*v_5 - 444404961000*nu*v_12*v_29 + 74432358000*nu*v_25*v_5 + 41924282400*nu*v_27*v_7 + 2848749750*potential*radial_speed*v_6 + 222202480500*potential*v_12*v_27 + 189871431750*potential*v_24 + 40221720*radial_speed*speed_squared*v_10 - 93555000*radial_speed*v_21 - 1614800880*radial_speed*v_23 + 107110080*radial_speed*v_3 - 359756397000*speed_squared*v_26 + 31670238600*speed_squared*v_27*v_5 + 14227012800*speed_squared*v_28*v_7 + 404804400*v_10*v_28 - 49378329000*v_19*v_28 - 37216179000*v_25*v_5 - 20962141200*v_27*v_7 - 5108103000*v_28*v_32, 421783362000*nu*v_14 + 1214514000*nu*v_15 - 41621580000*nu*v_17 - 40691851200*nu*v_18 + 184826880*nu*v_20 - 391658400*nu*v_21 - 747018720*nu*v_23 + 45176320*nu*v_3 - 694702008000*nu*v_33 - 1194177600*nu*v_34 - 53438616000*nu*v_35 + 347351004000*nu*v_37 + 14075661600*nu*v_38 + 18133869600*nu*v_40 + 4146357600*nu*v_41 - 210891681000*v_14 - 607257000*v_15 + 20810790000*v_17 + 20345925600*v_18 - 92413440*v_20 + 195829200*v_21 + 373509360*v_23 - 22588160*v_3 + 347351004000*v_33 + 597088800*v_34 + 26719308000*v_35 - 173675502000*v_37 - 7037830800*v_38 - 9066934800*v_40 - 2073178800*v_41, -235459224000*nu*v_26 - 1232431200*nu*v_30 + 16535534400*nu*v_31 + 840470400*nu*v_42 + 11525976000*nu*v_43 + 329642913600*nu*v_44 - 3931804800*nu*v_45 - 126785736000*nu*v_46 - 3926815200*nu*v_47 + 13661524800*nu*v_49 + 117729612000*v_26 + 616215600*v_30 - 8267767200*v_31 - 420235200*v_42 - 5762988000*v_43 - 164821456800*v_44 + 1965902400*v_45 + 63392868000*v_46 + 1963407600*v_47 - 6830762400*v_49, 20769210000*nu*potential*v_12*v_13 + 65999934000*nu*potential*v_8 + 151018560*nu*speed_squared*v_7 - 95208960*nu*v_10 + 7409556000*nu*v_11*v_5 - 76153770000*nu*v_11*v_50 + 561828960*nu*v_12*v_5 - 6765897600*nu*v_13*v_51 - 2301868800*nu*v_13*v_7 - 769230000*nu*v_19 + 38076885000*potential*speed_squared*v_11 + 384615000*potential*v_9 + 3382948800*speed_squared*v_13*v_5 + 47604480*v_10 - 10384605000*v_13*v_36 + 1150934400*v_13*v_7 - 32999967000*v_16 - 3704778000*v_22 - 280914480*v_32 - 75509280*v_39, -7409556000*nu*v_29 - 1580040000*nu*v_48 + 6652800*nu*v_52 - 1122660000*nu*v_53 + 6735960000*nu*v_54 + 728481600*nu*v_55 + 3704778000*v_29 + 790020000*v_48 - 3326400*v_52 + 561330000*v_53 - 3367980000*v_54 - 364240800*v_55),
    )

def S4_0(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    return (
        (1 - 2*nu, 0, 0, 0),
    )

def S4_1(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    return (
        (0, 3 - 6*nu, 0, 0),
    )

def S4_9(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential*radial_speed**7
    v_1 = potential**4
    v_2 = radial_speed*v_1
    v_3 = speed_squared**3
    v_4 = potential*v_3
    v_5 = radial_speed*v_4
    v_6 = radial_speed**5
    v_7 = potential*v_6
    v_8 = speed_squared*v_7
    v_9 = potential**3
    v_10 = speed_squared*v_9
    v_11 = radial_speed*v_10
    v_12 = potential**2
    v_13 = v_12*v_6
    v_14 = radial_speed**3
    v_15 = v_14*v_9
    v_16 = speed_squared**2
    v_17 = potential*v_16
    v_18 = v_14*v_17
    v_19 = v_12*v_16
    v_20 = radial_speed*v_19
    v_21 = v_12*v_14
    v_22 = speed_squared*v_21
    v_23 = radial_speed**6
    v_24 = radial_speed**4
    v_25 = radial_speed**2
    v_26 = potential*v_24
    v_27 = v_12*v_25
    v_28 = potential*speed_squared
    v_29 = speed_squared*v_12
    v_30 = v_25*v_28
    return (
        (-12162150*nu*v_0 - 152280*nu*v_11 - 1621620*nu*v_13 + 665280*nu*v_15 - 6548850*nu*v_18 + 43920*nu*v_2 - 319140*nu*v_20 + 1746360*nu*v_22 + 595350*nu*v_5 + 17027010*nu*v_8 + 6081075*v_0 + 76140*v_11 + 810810*v_13 - 332640*v_15 + 3274425*v_18 - 21960*v_2 + 159570*v_20 - 873180*v_22 - 297675*v_5 - 8513505*v_8, 6378750*nu*potential*v_16*v_25 + 20270250*nu*potential*v_23 - 23388750*nu*speed_squared*v_26 - 3016440*nu*speed_squared*v_27 + 25704*nu*speed_squared*v_9 - 29904*nu*v_1 + 210924*nu*v_12*v_16 + 4365900*nu*v_12*v_24 - 468720*nu*v_25*v_9 - 236250*nu*v_4 + 11694375*potential*speed_squared*v_24 - 10135125*potential*v_23 + 118125*potential*v_3 + 1508220*speed_squared*v_12*v_25 + 14952*v_1 - 12852*v_10 - 2182950*v_12*v_24 - 3189375*v_17*v_25 - 105462*v_19 + 234360*v_25*v_9, 10206000*nu*potential*speed_squared*v_14 + 1315440*nu*radial_speed*speed_squared*v_12 - 1701000*nu*radial_speed*v_17 - 60480*nu*radial_speed*v_9 - 3250800*nu*v_21 - 11226600*nu*v_7 + 850500*potential*radial_speed*v_16 + 5613300*potential*v_6 - 657720*radial_speed*v_29 + 30240*radial_speed*v_9 + 1625400*v_12*v_14 - 5103000*v_14*v_28, 97200*nu*v_17 + 2041200*nu*v_26 + 680400*nu*v_27 - 116640*nu*v_29 - 1360800*nu*v_30 + 29280*nu*v_9 - 48600*v_17 - 1020600*v_26 - 340200*v_27 + 58320*v_29 + 680400*v_30 - 14640*v_9),
    )

def S4_10(potential, radial_speed, speed_squared, nu, log_one, log_infrared, log_two):
    v_0 = potential**5
    v_1 = radial_speed**8
    v_2 = speed_squared**4
    v_3 = potential**4
    v_4 = radial_speed**6
    v_5 = potential**2
    v_6 = speed_squared**3
    v_7 = potential**3
    v_8 = radial_speed**4
    v_9 = speed_squared**2
    v_10 = radial_speed**2
    v_11 = potential*v_4
    v_12 = 340540200*nu
    v_13 = potential*v_9
    v_14 = v_10*v_7
    v_15 = potential*v_6
    v_16 = v_5*v_8
    v_17 = v_5*v_9
    v_18 = radial_speed**7
    v_19 = radial_speed*v_3
    v_20 = radial_speed*v_15
    v_21 = radial_speed**5
    v_22 = potential*v_21
    v_23 = speed_squared*v_22
    v_24 = speed_squared*v_7
    v_25 = radial_speed*v_24
    v_26 = v_21*v_5
    v_27 = radial_speed**3
    v_28 = v_27*v_7
    v_29 = v_13*v_27
    v_30 = radial_speed*v_17
    v_31 = v_27*v_5
    v_32 = speed_squared*v_31
    v_33 = potential*speed_squared
    v_34 = speed_squared*v_5
    return (
        (206756550*nu*potential*v_1 + 595350*nu*potential*v_2 + 170270100*nu*potential*v_8*v_9 + 3029400*nu*speed_squared*v_10*v_7 - 68108040*nu*speed_squared*v_16 + 170496*nu*speed_squared*v_3 - 14016*nu*v_0 - 26195400*nu*v_10*v_15 - 1837440*nu*v_10*v_3 + 18764460*nu*v_10*v_5*v_9 + 56756700*nu*v_4*v_5 - 678240*nu*v_5*v_6 - 9729720*nu*v_7*v_8 - 44064*nu*v_7*v_9 + 170270100*potential*speed_squared*v_4 - 103378275*potential*v_1 + 13097700*potential*v_10*v_6 - 297675*potential*v_2 - speed_squared*v_11*v_12 - 1514700*speed_squared*v_14 - 85248*speed_squared*v_3 + 34054020*speed_squared*v_5*v_8 + 7008*v_0 - 9382230*v_10*v_17 + 918720*v_10*v_3 - 85135050*v_13*v_8 - 28378350*v_4*v_5 + 339120*v_5*v_6 + 4864860*v_7*v_8 + 22032*v_7*v_9, 1497600*nu*v_19 + 16669800*nu*v_20 + 476756280*nu*v_23 + 881280*nu*v_25 - 118378260*nu*v_26 + 3160080*nu*v_28 - 183367800*nu*v_29 - 17037540*nu*v_30 + 106527960*nu*v_32 - potential*v_12*v_18 + 170270100*potential*v_18 - 748800*v_19 - 8334900*v_20 - 238378140*v_23 - 440640*v_25 + 59189130*v_26 - 1580040*v_28 + 91683900*v_29 + 8518770*v_30 - 53263980*v_32, 58684500*nu*potential*v_10*v_9 + 186486300*nu*potential*v_4 - 48671280*nu*v_10*v_34 + 4808160*nu*v_10*v_7 - 2173500*nu*v_15 - 974592*nu*v_24 - 87168*nu*v_3 - 215176500*nu*v_33*v_8 + 77338800*nu*v_5*v_8 + 3146688*nu*v_5*v_9 + 107588250*potential*speed_squared*v_8 + 1086750*potential*v_6 + 24335640*speed_squared*v_10*v_5 + 487296*speed_squared*v_7 - 29342250*v_10*v_13 - 93243150*v_11 - 2404080*v_14 - 38669400*v_16 - 1573344*v_17 + 43584*v_3, 30618000*nu*potential*speed_squared*v_27 + 5942160*nu*radial_speed*speed_squared*v_5 - 5103000*nu*radial_speed*v_13 - 1451520*nu*radial_speed*v_7 - 33679800*nu*v_22 - 15498000*nu*v_31 + 2551500*potential*radial_speed*v_9 + 16839900*potential*v_21 - 2971080*radial_speed*v_34 + 725760*radial_speed*v_7 - 15309000*v_27*v_33 + 7749000*v_27*v_5),
    )
