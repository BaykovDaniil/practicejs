import { AmbientLight, BoxGeometry, Color, Float32BufferAttribute, Mesh,
  MeshPhongMaterial, PerspectiveCamera, PointLight, Scene, Vector3, WebGLRenderer,
} from '/three/build/three.module.js';

import { GUI } from '/three/examples/jsm/libs/lil-gui.module.min.js';
import { OrbitControls } from '/three/examples/jsm/controls/OrbitControls.js';

import { Struct2d } from "./struct2d.js";
import { Truss2d } from "./truss2d.js";
import { Isoparametric2d } from "./isoparametric2d.js";
import { BufferGeometry } from 'three';
import { MeshBasicMaterial } from 'three';

export class FEM {

  constructor(model) {

    this.frameValue = 0;
    this.frameInk = 5e-2;

    this.model = model;
  	this.container = document.getElementById( 'three' );

  	this.scene = new Scene();
  	this.scene.background = new Color( 0x8FBCD4 );

  	this.camera = new PerspectiveCamera( 45, window.innerWidth / window.innerHeight, 1, 20 );
  	this.camera.position.z = 10;
  	this.scene.add( this.camera );

  	this.scene.add( new AmbientLight( 0x8FBCD4, 1.5 ) );

  	const pointLight = new PointLight( 0xffffff, 1 );
  	this.camera.add( pointLight );

  	const geometry = this.createGeometry();

  	const material = new MeshBasicMaterial( {
  		// color: 0xff0000,
      // flatShading: true,
      wireframe: false,
      vertexColors: true
  	} );

    this.mesh = new Mesh(geometry, material);
    window.morphTargetInfluences = this.mesh.morphTargetInfluences;
  	this.scene.add( this.mesh );

  	// this.initGUI();

  	this.renderer = new WebGLRenderer( { antialias: true } );
  	this.renderer.setPixelRatio( window.devicePixelRatio );
    this.renderer.setSize(window.innerWidth, window.innerHeight);
    // отдельный метод
  	this.renderer.setAnimationLoop( this.animation.bind( this ) );
  	this.container.appendChild( this.renderer.domElement );

  	const controls = new OrbitControls( this.camera, this.renderer.domElement );
  	controls.enableZoom = false;

  	window.addEventListener( 'resize', this.onWindowResize.bind( this ) );

  }

  animation() {
    this.renderer.render(this.scene, this.camera);
    this.mesh.morphTargetInfluences[0] += this.frameInk;
    if (this.mesh.morphTargetInfluences[0] > 1) this.frameInk *= -1;
    if (this.mesh.morphTargetInfluences[0] < -1) this.frameInk *= -1;
  }

	createGeometry() {

    const node = this.model.node;
    const elem = this.model.elem;
    const result = this.model.result;
    const ndim = this.model.ndim;
    const udim = this.model.udim;
    const edim = this.model.edim;
    const nsize = this.model.nsize;
    const esize = this.model.esize;
//
//     const positions = [];
//     const displacements = [];
//     const i = [];
//     const edges = new Set();
//
//    	for ( let P = 0; P < nsize; P ++ ) {
//
// 			positions.push( node[ P * ndim ], node[ P * ndim + 1 ], 0 );
// 			displacements.push( result[ P * udim ], result[ P * udim + 1 ], 0 );
//
// 		}
//
//     for (let ie = 0; ie < esize; ie++){
//       for (let p = 0; p < edim; p++){
//
//         const P = elem[ie * edim + p];
//         const Q = elem[ie * edim + (p + 1) % edim];
//         const edge = '${Math.min(P, Q)}, ${Math.max(P,Q)}';
//
//         if (edges.has(edge))
//           continue;
//         edges.add(edge);
//         i.push(P, Q);
//       }
//     }

    const scale = 1.2;
    const scale2 = 1e3;
    const geometry = new BufferGeometry;

    geometry.morphAttributes.position = [];

    const defPositions = [];
    const dis = [];

    const position = [];
    const color = [];
    let max = 0;
    let min = 100;
    let r = 0;
    this.initia_colors();

    for (let i = 0; i < nsize * udim / 2; i++){
      r = Math.sqrt(result[2 * i] * result[2 * i] + result[2 * i + 1] * result[2 * i + 1]);
      if (r > max)
        max = r;
      if (r < min)
        min = r;
    }

    for (let ie = 0; ie < esize; ie++){
      const P = [];
      for (let p = 0; p < edim; p++){
        P.push(elem[ie * edim + p]);
      }

      position.push(
        node[ndim * P[0] + 0], node[ndim * P[0] + 1], 0, //v0
        node[ndim * P[1] + 0], node[ndim * P[1] + 1], 0, //v1
        node[ndim * P[2] + 0], node[ndim * P[2] + 1], 0, //v2

        node[ndim * P[0] + 0], node[ndim * P[0] + 1], 0, //v0
        node[ndim * P[2] + 0], node[ndim * P[2] + 1], 0, //v2
        node[ndim * P[3] + 0], node[ndim * P[3] + 1], 0, //v3
      );
      color.push(
        ...this.colorFunc(max, min, Math.sqrt(result[2 * P[0] + 0]*result[2 * P[0] + 0] + result[2 * P[0] + 1]*result[2 * P[0] + 1])), //v0
        ...this.colorFunc(max, min, Math.sqrt(result[2 * P[1] + 0]*result[2 * P[1] + 0] + result[2 * P[1] + 1]*result[2 * P[1] + 1])), //v1
        ...this.colorFunc(max, min, Math.sqrt(result[2 * P[2] + 0]*result[2 * P[2] + 0] + result[2 * P[2] + 1]*result[2 * P[2] + 1])), //v2

        ...this.colorFunc(max, min, Math.sqrt(result[2 * P[0] + 0]*result[2 * P[0] + 0] + result[2 * P[0] + 1]*result[2 * P[0] + 1])), //v0
        ...this.colorFunc(max, min, Math.sqrt(result[2 * P[2] + 0]*result[2 * P[2] + 0] + result[2 * P[2] + 1]*result[2 * P[2] + 1])), //v2
        ...this.colorFunc(max, min, Math.sqrt(result[2 * P[3] + 0]*result[2 * P[3] + 0] + result[2 * P[3] + 1]*result[2 * P[3] + 1])), //v3
      );
      dis.push(
        scale2 * result[2 * P[0] + 0], scale2 * result[2 * P[0] + 1], 0,
        scale2 * result[2 * P[1] + 0], scale2 * result[2 * P[1] + 1], 0,
        scale2 * result[2 * P[2] + 0], scale2 * result[2 * P[2] + 1], 0,

        scale2 * result[2 * P[0] + 0], scale2 * result[2 * P[0] + 1], 0,
        scale2 * result[2 * P[2] + 0], scale2 * result[2 * P[2] + 1], 0,
        scale2 * result[2 * P[3] + 0], scale2 * result[2 * P[3] + 1], 0,
      )
    }

    geometry.setAttribute('position', new Float32BufferAttribute(position, 3));
    geometry.setAttribute('color', new Float32BufferAttribute(color, 3));
    // const positionAttribute = geometry.attributes.position;

//     for (let i = 0; i < positionAttribute.count; i++){
//
//       const x = positionAttribute.getX(i);
//       const y = positionAttribute.getY(i);
//       const z = positionAttribute.getZ(i);
//
//       // defPositions.push(
//       //   x * scale,
//       //   y * scale,
//       //   z * scale
//       // )
//
//     }
//
//     const position2 = []
//     for (let ie = 0; ie < esize; ie++){
//       const P = [];
//       for (let p = 0; p < edim; p++){
//         P.push(elem[ie * edim + p]);
//       }
//
//       position2.push(
//         node[ndim * P[0] + 0], node[ndim * P[0] + 1], 0, //v0
//         node[ndim * P[1] + 0], node[ndim * P[1] + 1], 0, //v1
//         node[ndim * P[2] + 0], node[ndim * P[2] + 1], 0, //v2
//
//         node[ndim * P[0] + 0], node[ndim * P[0] + 1], 0, //v0
//         node[ndim * P[2] + 0], node[ndim * P[2] + 1], 0, //v2
//         node[ndim * P[3] + 0], node[ndim * P[3] + 1], 0, //v3
//       );
//       dis.push(
//         scale2*result[2 * P[0] + 0], scale2*result[2 * P[0] + 1], 0,
//         scale2*result[2 * P[1] + 0], scale2*result[2 * P[1] + 1], 0,
//         scale2*result[2 * P[2] + 0], scale2*result[2 * P[2] + 1], 0,
//
//         scale2*result[2 * P[0] + 0], scale2*result[2 * P[0] + 1], 0,
//         scale2*result[2 * P[2] + 0], scale2*result[2 * P[2] + 1], 0,
//         scale2*result[2 * P[3] + 0], scale2*result[2 * P[3] + 1], 0,
//       )
//     }

    for (let i = 0; i < position.length; i++)
      defPositions.push(position[i] + dis[i])

    // geometry.morphTargetsRelative = true;
    // geometry.morphAttributes.position = [new Float32BufferAttribute(dis, 3)];
    geometry.morphAttributes.position[0] = new Float32BufferAttribute(defPositions, 3);
    geometry.computeBoundingBox();
    return geometry;

  }

  initia_colors() {
    this.colors = new Array(4);
    this.points = new Array(4);

    this.colors[0]=[0.,0.,0.6];
    this.colors[1]=[0.,1.,1.];
    this.colors[2]=[0.0,1.0,0.];
    this.colors[3]=[1.0,1.0,0.];
    this.colors[4]=[1.0,0.0,0.];
    this.points[0]=0.;
    this.points[1]=0.15;
    this.points[2]=0.5;
    this.points[3]=0.65;
    this.points[4]=1.0;
  }

  gradian(c1, c2, a) {
    return [
      c1[0] + a * (c2[0] - c1[0]),
      c1[1] + a * (c2[1] - c1[1]),
      c1[2] + a * (c2[2] - c1[2])
    ];
  }

  colorFunc(max, min, r) {

    const weight = ((max - min) * r - max * min + min * min) / (max * max - min * max - min * max + min * min);

    if(weight <= this.points[0]){
      return this.colors[0];
    }
    if(weight >= this.points[4]){
      return this.colors[4];
    }
    for(let i=1; i < 5; i++){
      if(weight < this.points[i]){
        const a = (weight - this.points[i-1]) / (this.points[i] - this.points[i-1]);
          return this.gradian(this.colors[i-1], this.colors[i], a);
      }
    }
    return [1, 1, 1];

  }

	initGUI() {

		// Set up dat.GUI to control targets
		const params = {
			scale: 1,
		};
    const gui = new GUI({ title: 'Morph Targets' });
    this.mesh.morphTargetInfluences[0] = params.scale;

		gui.add( params, 'scale', 0).onChange( function ( value ) {

			this.mesh.morphTargetInfluences[ 0 ] = value;

		}.bind( this ) );

	}

	onWindowResize() {

		this.camera.aspect = window.innerWidth / window.innerHeight;
		this.camera.updateProjectionMatrix();

		this.renderer.setSize( window.innerWidth, window.innerHeight );

	}

}

// window.Struct2d = new Struct2d();
// window.Truss2d = new Truss2d();
window.Isoparametric2d = new Isoparametric2d();
window.FEM = new FEM(window.Isoparametric2d);
