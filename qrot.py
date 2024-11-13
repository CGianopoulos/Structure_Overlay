import numpy as np

def cross(v1, v2):
    n = np.array([ v1[1]*v2[2]-v1[2]*v2[1], 
                  v1[2]*v2[0]-v1[0]*v2[2], 
                  v1[0]*v2[1]-v1[1]*v2[0]  ])
    mag = (n[0]**2+ n[1]**2 + n[2]**2 )**0.5
    n_norm =  n/mag
    return n, n_norm


def Quat_to_Rot(direction, angle):
    q = np.array( [np.cos(angle/2), direction[0]*np.sin(angle/2), 
                   direction[1]*np.sin(angle/2), direction[2]*np.sin(angle/2) ])
    mag = 0
    for i in q: 
        mag += i**2
        
    q = q/mag
    print(q, mag)
    RotMat = np.array( [
                    [1-2*q[2]**2 -2*q[3]**2, 2*(q[1]*q[2]- q[0]*q[3]), 2*(q[1]*q[3]+q[0]*q[2]), 0 ],
                      [2*(q[1]*q[2]+q[0]*q[3]), 1-2*q[1]**2 - 2*q[3]**2, 2*(q[2]*q[3] - q[0]*q[1]), 0 ],
                      [2*(q[1]*q[3]-q[0]*q[2]), 2*(q[2]*q[3] + q[0]*q[1]), 1-2*q[1]**2 - 2*q[2]**2, 0],
                      [0,0,0,1]
                      ] )

    detrmat = (
        (RotMat[0,0] * ( RotMat[1,1]*RotMat[2,2]-RotMat[1,2]*RotMat[2,1] ) )
               + ( RotMat[0,1] * ( RotMat[1,2]*RotMat[2,1]-RotMat[1,0]*RotMat[2,2] ) )
               + ( RotMat[0,2] * ( RotMat[1,0]*RotMat[2,1]-RotMat[1,1]*RotMat[2,0] ) )
               )
    determinant = np.linalg.det(RotMat)
   
    while abs(determinant-1) > 0.000000000000001:
        RotMat = RotMat / (determinant)**0.5
        determinant = np.linalg.det(RotMat)
        detrmat = ((RotMat[0,0] * (RotMat[1,1]*RotMat[2,2]-RotMat[1,2]*RotMat[2,1]) )
               + (RotMat[0,1] * (RotMat[1,2]*RotMat[2,1]-RotMat[1,0]*RotMat[2,2]) )
               + (RotMat[0,2] * (RotMat[1,0]*RotMat[2,1]-RotMat[1,1]*RotMat[2,0]) )
               )
        

    print(RotMat, determinant)
                     
    return RotMat

def RotPts(rmat, atoms):

    new_coords = []
    for line in range(len(atoms)):
        coord = atoms[line]

        pt = np.array([ [float(coord[1])], [float(coord[2])], [float(coord[3])], [0.0] ] )
        ffac = 1
        new_pt = ffac *np.mat(rmat) * np.mat( pt )
        new_coord = [coord[0] , new_pt[0,0] , new_pt[1,0] , new_pt[2,0] ]

        new_coords.append(new_coord)

    return new_coords

def MkFlt(atoms):
    new_coords = []
    for line in range(len(atoms)-2):
        coord = atoms[line+2]
        pt = np.array([ [float(coord[1])], [float(coord[2])], [float(coord[3])] ] )
        new_coord = [coord[0] , pt[0,0] , pt[1,0] , pt[2,0] ]
        new_coords.append(new_coord)
    return new_coords
        

def get_xyz(file):
    atom_list = []
    with open(file) as f:
        for line in f: 
            line = line.strip('')
            #print(line)
            atom_list.append(((line.strip().split() )))
            
        f.close()
    
    pts = [ [float(atom_list[2][1]),float(atom_list[2][2]),float(atom_list[2][3])],
            [float(atom_list[3][1]),float(atom_list[3][2]),float(atom_list[3][3])],
            [float(atom_list[4][1]),float(atom_list[4][2]),float(atom_list[4][3])]
          ]

    return atom_list, pts

def get_angle(new_m1,new_m2): 
    
    dot = new_m1[2][1]*new_m2[2][1]+ new_m1[2][2]*new_m2[2][2]+ new_m1[2][3]*new_m2[2][3]
    dot = dot / ( (new_m1[2][1]**2+new_m1[2][2]**2+new_m1[2][3]**2)**0.5 * (new_m2[2][1]**2+new_m2[2][2]**2+new_m2[2][3]**2)**0.5 )
    angle = np.arccos(dot)
    
    return angle
    
def Translate(m1, m2):
    #print(m1[0],m2[0])    
    t1 = np.array([ m1[0][1],m1[0][2],m1[0][3] ])
    t2 = np.array([ m2[0][1],m2[0][2],m2[0][3] ])
    for i in range(len(m1)):
        m1[i][1] = m1[i][1] - t1[0] 
        m1[i][2] = m1[i][2] - t1[1]
        m1[i][3] = m1[i][3] - t1[2]
    new_m1=m1

    for i in range(len(m2)):
        m2[i][1] = m2[i][1] - t2[0] 
        m2[i][2] = m2[i][2] - t2[1]
        m2[i][3] = m2[i][3] - t2[2]
    new_m2=m2
    
    dot = new_m1[2][1]*new_m2[2][1]+ new_m1[2][2]*new_m2[2][2]+ new_m1[2][3]*new_m2[2][3]
    dot = dot / ( (new_m1[2][1]**2+new_m1[2][2]**2+new_m1[2][3]**2)**0.5 * (new_m2[2][1]**2+new_m2[2][2]**2+new_m2[2][3]**2)**0.5 )
    angle = np.arccos(dot)

    return new_m1, new_m2, angle

def Translate2(m1,m2):
    t1 = np.array([ m1[0][1],m1[0][2],m1[0][3] ])
    t2 = np.array([ m2[0][1],m2[0][2],m2[0][3] ])
    for i in range(len(m1)):
        m1[i][1] = m1[i][1] - t1[0] 
        m1[i][2] = m1[i][2] - t1[1]
        m1[i][3] = m1[i][3] - t1[2]
    new_m1=m1

    for i in range(len(m2)):
        m2[i][1] = m2[i][1] - t2[0] 
        m2[i][2] = m2[i][2] - t2[1]
        m2[i][3] = m2[i][3] - t2[2]
    new_m2=m2
    
    dot = new_m1[2][1]*0+ new_m1[2][2]*1+ new_m1[2][3]*0
    dot = dot / ( (new_m1[2][1]**2+new_m1[2][2]**2+new_m1[2][3]**2)**0.5 * (0**2+1**2+0**2)**0.5 )
    angle_m1 = np.arccos(dot)
    
    dot = 0*new_m2[2][1]+ 1*new_m2[2][2]+ 0*new_m2[2][3]
    dot = dot / ( (0**2+1**2+0**2)**0.5 * (new_m2[2][1]**2+new_m2[2][2]**2+new_m2[2][3]**2)**0.5 )
    angle_m2 = np.arccos(dot)

    return new_m1, new_m2, angle_m1, angle_m2

 
#mol1, pts = get_xyz('alphapyrr.xyz')  
#mol1, pts = get_xyz('mesoc6f5.xyz')   
file1 = input('Enter your first xyz file: ')
file2 = input('Enter your second xyz file: ')
mol1, pts = get_xyz(file1)
       
p1a = np.asarray(pts[0])
p2a = np.asarray(pts[1])
p3a = np.asarray(pts[2])

#mol2,pts = get_xyz('mesoc6f5.xyz')
#mol2,pts = get_xyz('alphapyrr.xyz')
mol2, pts = get_xyz(file2)
p1b = np.asarray(pts[0])
p2b = np.asarray(pts[1])
p3b = np.asarray(pts[2])

v1a = p2a - p1a
v2a = p3a - p1a

v1b = p2b - p1b
v2b = p3b - p1b

n1, n1_norm = cross(v1a, v2a)
n2, n2_norm = cross(v1b, v2b)
n3, n3_norm = cross(n1, n2)
n1dotn2 = n1_norm @ n2_norm 


n1dotn2 = n1_norm[0]*n2_norm[0] +  n1_norm[1]*n2_norm[1]+  n1_norm[2]*n2_norm[2]

angle = np.arccos(n1dotn2)


rmat = Quat_to_Rot(n3_norm, angle)
newmol1 = RotPts(rmat,mol1[2:])
newmol2 = MkFlt(mol2)

newmol1, newmol2, angle2 = Translate( newmol1, newmol2)
rmat2 = Quat_to_Rot(n2_norm, angle2)
newmol1=RotPts(rmat2,newmol1)


#newmol1, newmol2, angle1, angle2 = Translate2( newmol1, newmol2)
#rmat2 = Quat_to_Rot(n2_norm, angle1)
#newmol1=RotPts(rmat2,newmol1)
#rmat2 = Quat_to_Rot(n2_norm, angle2)
#newmol2=RotPts(rmat2,newmol2)

while ((newmol1[1][1] - newmol2[1][1])**2 + (newmol1[1][2] - newmol2[1][2])**2 + (newmol1[1][3] - newmol2[1][3])**2)**0.5 > 0.3 :
    angle2 = get_angle( newmol1, newmol2)
    rmat2 = Quat_to_Rot(n2_norm, angle2)
    newmol1=RotPts(rmat2,newmol1)
    print( ((newmol1[1][1] - newmol2[1][1])**2 + (newmol1[1][2] - newmol2[1][2])**2 + (newmol1[1][3] - newmol2[1][3])**2)**0.5)


print(newmol1[1][1] - newmol2[1][1])
print(newmol1[1][2] - newmol2[1][2])
print(newmol1[1][3] - newmol2[1][3])
print( ((newmol1[1][1] - newmol2[1][1])**2 + (newmol1[1][2] - newmol2[1][2])**2 + (newmol1[1][3] - newmol2[1][3])**2)**0.5)

with open('qrotout.xyz','w') as f:
    f.write(str( int(str(mol1[0])[2:-2])+int(str(mol2[0])[2:-2]) )+'\n' )
    f.write(str(mol1[1])[2:-2]+" + " +str(mol2[1])[2:-2] +'\n' )
    for line in newmol1:
        f.write( str(line[0]) +'  ' )
        f.write( format(line[1], ".6f") + "  " )
        f.write( format(line[2], ".6f") + "  " )
        f.write( format(line[3], ".6f") + "\n" )
    for line in range(len(mol2)-2):
        f.write( str( mol2[line+2][0]) +'  ' )
        f.write( format( newmol2[line][1], ".6f") + "  " )
        f.write( format( newmol2[line][2], ".6f") + "  " )
        f.write( format( newmol2[line][3], ".6f") + "\n" )

    f.close()




