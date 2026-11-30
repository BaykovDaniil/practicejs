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
  		color: 0xff0000,
      // flatShading: true,
      wireframe: true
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
      dis.push(
        scale2*result[2 * P[0] + 0], scale2*result[2 * P[0] + 1], 0,
        scale2*result[2 * P[1] + 0], scale2*result[2 * P[1] + 1], 0,
        scale2*result[2 * P[2] + 0], scale2*result[2 * P[2] + 1], 0,

        scale2*result[2 * P[0] + 0], scale2*result[2 * P[0] + 1], 0,
        scale2*result[2 * P[2] + 0], scale2*result[2 * P[2] + 1], 0,
        scale2*result[2 * P[3] + 0], scale2*result[2 * P[3] + 1], 0,
      )
    }

    geometry.setAttribute('position', new Float32BufferAttribute(position, 3));
    const positionAttribute = geometry.attributes.position;

    for (let i = 0; i < positionAttribute.count; i++){

      const x = positionAttribute.getX(i);
      const y = positionAttribute.getY(i);
      const z = positionAttribute.getZ(i);

      // defPositions.push(
      //   x * scale,
      //   y * scale,
      //   z * scale
      // )

    }
//
    const position2 = []
    for (let ie = 0; ie < esize; ie++){
      const P = [];
      for (let p = 0; p < edim; p++){
        P.push(elem[ie * edim + p]);
      }

      position2.push(
        node[ndim * P[0] + 0], node[ndim * P[0] + 1], 0, //v0
        node[ndim * P[1] + 0], node[ndim * P[1] + 1], 0, //v1
        node[ndim * P[2] + 0], node[ndim * P[2] + 1], 0, //v2

        node[ndim * P[0] + 0], node[ndim * P[0] + 1], 0, //v0
        node[ndim * P[2] + 0], node[ndim * P[2] + 1], 0, //v2
        node[ndim * P[3] + 0], node[ndim * P[3] + 1], 0, //v3
      );
      dis.push(
        scale2*result[2 * P[0] + 0], scale2*result[2 * P[0] + 1], 0,
        scale2*result[2 * P[1] + 0], scale2*result[2 * P[1] + 1], 0,
        scale2*result[2 * P[2] + 0], scale2*result[2 * P[2] + 1], 0,

        scale2*result[2 * P[0] + 0], scale2*result[2 * P[0] + 1], 0,
        scale2*result[2 * P[2] + 0], scale2*result[2 * P[2] + 1], 0,
        scale2*result[2 * P[3] + 0], scale2*result[2 * P[3] + 1], 0,
      )
    }

    for (let i = 0; i < position2.length; i++)
      defPositions.push(position[i] + dis[i])

    // geometry.morphTargetsRelative = true;
    // geometry.morphAttributes.position = [new Float32BufferAttribute(dis, 3)];
    geometry.morphAttributes.position[0] = new Float32BufferAttribute(defPositions, 3);
    geometry.computeBoundingBox();
    return geometry;



    // geometry.setIndex(i);
    // geometry.computeBoundingBox();

    // geometry.morphTargetsRelative = true;
    // geometry.morphAttributes.position = [new Float32BufferAttribute(displacements, 3)];
    return geometry;

		// create an empty array to  hold targets for the attribute we want to morph
		// morphing positions and normals is supported
		geometry.morphAttributes.position = [];

		// the original positions of the cube's vertices
		// const positionAttribute = geometry.attributes.position;

		// for the first morph target we'll move the cube's vertices onto the surface of a sphere
		const spherePositions = [];

		// for the second morph target, we'll twist the cubes vertices
		const twistPositions = [];
		const direction = new Vector3( 1, 0, 0 );
		const vertex = new Vector3();

		for ( let i = 0; i < positionAttribute.count; i ++ ) {

			const x = positionAttribute.getX( i );
			const y = positionAttribute.getY( i );
			const z = positionAttribute.getZ( i );

			spherePositions.push(

				x * Math.sqrt( 1 - ( y * y / 2 ) - ( z * z / 2 ) + ( y * y * z * z / 3 ) ),
				y * Math.sqrt( 1 - ( z * z / 2 ) - ( x * x / 2 ) + ( z * z * x * x / 3 ) ),
				z * Math.sqrt( 1 - ( x * x / 2 ) - ( y * y / 2 ) + ( x * x * y * y / 3 ) )

			);

			// stretch along the x-axis so we can see the twist better
			vertex.set( x * 2, y, z );

			vertex.applyAxisAngle( direction, Math.PI * x / 2 ).toArray( twistPositions, twistPositions.length );

		}

		// add the spherical positions as the first morph target
		geometry.morphAttributes.position[ 0 ] = new Float32BufferAttribute( spherePositions, 3 );

		// add the twisted positions as the second morph target
		geometry.morphAttributes.position[ 1 ] = new Float32BufferAttribute( twistPositions, 3 );

		return geometry;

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
