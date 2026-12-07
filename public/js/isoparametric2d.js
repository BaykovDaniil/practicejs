import { Vector3 } from "three";
import { axialForcesPrint, cg, logm, printResult, printSCR } from "./helper.js";
// import { sqrt } from "three/tsl";
// COO -> CSR на следующую пару сделать
// на следующей парепосчитаем перемещения, напряжения, деформации с тепловыми расширениями и морфирование, поверхностные силы(численно интегрировать, [ie, грань, P])
// поверхностыне силы и бесконечные конечные элементы
// для селективного использовать v=0.49999 и справнить
// массовые силы, поверхностные, тепловые
//
// реализовать тепловое расширение - доп нагрузка и пересчет напрядений
//
// создать тепловую карту поля перемещений от min до max
// https://www.shadertoy.com/view/4sfyWn

class Isoparametric2d {

  static edim = 4; // количество узлов элемента
  static ndim = 2; // степень свободы узла на плоскости 2Д
  static udim = 2;
  static kdim = this.udim * this.edim;
  constructor(flag = "ПД") {
    this.edim = Isoparametric2d.edim;
    this.ndim = Isoparametric2d.ndim;
    this.udim = Isoparametric2d.udim;
    this.kdim = Isoparametric2d.kdim;

    // this.pdim = 3;
    this.elem = [
      0, 1, 2, 3
    ];

    this.node = [// [cm]
      -0.5, -0.5,
      0.5, -0.5,
      0.5, 0.5,
      -0.5, 0.5
    ];

    this.elastic = [20.6, 0.3]; // { [MN/cm2], [1]}: модуль Юнга и коэфф. Пуассона
    this.flag = flag; // "ПД" — плоская деформация, "ПН" — плоское напряжение
    this.thikness = 1.0; // [cm]: толщина
    this.alpha = 11.3e-06;
    this.thetta = 10;
    // this.eparam = [ // E|N/cm2|, A|cm2|, J|cm4| by element
    //   20e+6, 30, 400,
    // ];

    this.load = [ // [ux,uy]
        0.0, 0.0,
        0.0, 0.0,
        0.0, 0.0,
        0.0, 0.0
    ];

    this.surfaceLoads = [ // [ie, грань, P], грань локальными номерами узлов
      [0, 2, 2e-3],
    ];


    // this.ieload = { // [py,mz]
    //     0: [10, 10],
    //     1: [10, 10]
    // };

    // Только нулевые!!!!
    this.bound = [ // [cm]: Кинематические граничные условия
      0.0, 0.0,
      0.0, 0.0,
      undefined, undefined,
      undefined, undefined,
    ];

    this.infinite = {};






// const a = 1;
// const R = 8 * a;
// const nTheta = 256;
// const nRadial = 96;
// const T = 1;
//
// this.kirschSectors = nTheta;
// this.kirschT = T;
// this.elastic = [20.6, 0.3];
// this.flag = "ПН";
// this.thikness = 1.0;
// this.alpha = 11.3e-6;
// this.thetta = 0;
//
// this.node = [];
// this.elem = [];
// this.infinite = {};
// this.surfaceLoads = [];
//
// for (let j = 0; j <= nRadial; j++) {
//   for (let k = 0; k < nTheta; k++) {
//     const theta = 2 * Math.PI * k / nTheta;
//     const c = Math.cos(theta), s = Math.sin(theta);
//     const rMax = R / Math.max(Math.abs(c), Math.abs(s));
//     const r = a * (rMax / a) ** (j / nRadial);
//     this.node.push(r * c, r * s);
//   }
// }
//
// for (let k = 0; k < nTheta; k++) {
//   const P = nRadial * nTheta + k;
//   this.node.push(2 * this.node[2*P], 2 * this.node[2*P + 1]);
// }
//
// for (let j = 0; j < nRadial; j++) {
//   for (let k = 0; k < nTheta; k++) {
//     const k1 = (k + 1) % nTheta;
//     const i = j * nTheta + k, i1 = j * nTheta + k1;
//     this.elem.push(i, i + nTheta, i1 + nTheta, i1);
//   }
// }
//
// for (let k = 0; k < nTheta; k++) {
//   const k1 = (k + 1) % nTheta;
//   const P = nRadial * nTheta + k1, P1 = nRadial * nTheta + k;
//   const Q = P + nTheta, Q1 = P1 + nTheta;
//   const ie = this.elem.length / 4;
//   this.elem.push(P, Q, Q1, P1);
//   this.infinite[ie] = true;
//
//   const theta = 2 * Math.PI * (k + 0.5) / nTheta;
//   if (Math.abs(Math.cos(theta)) > Math.abs(Math.sin(theta))) {
//     this.surfaceLoads.push([ie, 1, -T]);
//   }
// }
//
// this.load  = new Array(this.node.length).fill(0);
// this.bound = new Array(this.node.length).fill(undefined);

    this.solve();
  }

  get esize() {
    return this.elem.length / this.edim;
  }

  get nsize() {
    return this.node.length / this.ndim;
  }

  printSCR_Matrix(M, N, nz, val, I, J) {

    const matrix = new Array(N * M);
    for (let i = 0; i < M * N; i++) {
        matrix[i] = 0;
    }

    for (let i = 0; i < M; i++){
      const start = I[i];
      const end = I[i+1];

      for(let j = start; j < end; j++){
        const col = J[j];
        const value = val[j];
        matrix[i * N + col] = value;
      }
    }

    logm('Matrix from CSR', N, matrix, [], 8, 3);

  }

  getForm(result, xi1, xi2) { // result -> N_p(xi1,xi2)

    result[0] = 1 / 4 * (1 - xi1)*(1 - xi2);
    result[1] = 1 / 4 * (1 + xi1)*(1 - xi2);
    result[2] = 1 / 4 * (1 + xi1)*(1 + xi2);
    result[3] = 1 / 4 * (1 - xi1)*(1 + xi2);

  }

  getFormDeriv(result, xi1, xi2) {

    result[0] = -1 / 4 * (1 - xi2);
    result[1] =  1 / 4 * (1 - xi2);
    result[2] =  1 / 4 * (1 + xi2);
    result[3] = -1 / 4 * (1 + xi2);

    result[4] = -1 / 4 * (1 - xi1);
    result[5] = -1 / 4 * (1 + xi1);
    result[6] =  1 / 4 * (1 + xi1);
    result[7] =  1 / 4 * (1 - xi1);

  }

  infiniteDeriv(xi, eta) {
    const N1 = (1 + eta) / 2;
    const N0 = (1 - eta) / 2;
    const NP = -2 * xi / (1 - xi);
    const NQ = (1 + xi) / (1 - xi);
    const dQ = 2 / (1 - xi)**2;

    // P, Q, Q1, P1: 4 Dxi, 4 Deta.
    return [
      [-N1*dQ, N1*dQ, N0*dQ, -N0*dQ, NP/2, NQ/2, -NQ/2, -NP/2],
      [-N1/2, 0, 0, -N0/2, (1-xi)/4, 0, 0, -(1-xi)/4],
    ];
  }

  getJacMartix(result, xi1, xi2, x1, x2, x3, x4, y1, y2, y3, y4) {

    const deriv = new Array(8);
    this.getFormDeriv(deriv, xi1, xi2);
    const x = [x1, x2, x3, x4];
    const y = [y1, y2, y3, y4];

    // J = [dx/dxi1, dx/dxi2; dy/dxi1, dy/dxi2], построчно
    result[0] = 0;
    result[1] = 0;
    result[2] = 0;
    result[3] = 0;
    for (let i = 0; i < this.edim; i++) {
      result[0] += deriv[i] * x[i];
      result[1] += deriv[this.edim + i] * x[i];
      result[2] += deriv[i] * y[i];
      result[3] += deriv[this.edim + i] * y[i];
    }

  }

  getJacMartix_opt(result, deriv, x, y) {

    result[0] = 0;
    result[1] = 0;
    result[2] = 0;
    result[3] = 0;

    for (let p = 0; p < this.edim; p++) {
      result[0] += deriv[p] * x[p];
      result[1] += deriv[this.edim + p] * x[p];
      result[2] += deriv[p] * y[p];
      result[3] += deriv[this.edim + p] * y[p];
    }

  }

  getJacobian(jacMatrix) {
    return jacMatrix[0] * jacMatrix[3] - jacMatrix[1] * jacMatrix[2];
  }

  getJacInverse(result, jacMatrix) {

    const [a, b, c, d] = jacMatrix;
    const det = this.getJacobian(jacMatrix);

    result[0] = d / det;
    result[1] = -b / det;
    result[2] = -c / det;
    result[3] = a / det;

  }

  getPortrait(result) {

    result.length = this.nsize;

    for(let P = 0; P < this.nsize; P++) {
      result[P] = [];
    }

    for(let ie = 0; ie < this.esize; ie++) {
      for(let p = 0; p < this.edim; p++) {

        const P = this.elem[ie * this.edim + p];

        for(let q = 0; q < this.edim; q++) {

          const Q = this.elem[ie * this.edim + q];

          if(Q < P) {
            continue;
          }


          // вынести
          let i = 0;
          while(i < result[P].length && result[P][i] < Q) {
            i++;
          }

          if(result[P][i] !== Q) {
            result[P].splice(i, 0, Q);
          }

          // if(result[P].indexOf(Q) === -1) {
          //   // result[P].push(Q);
          //   if(Q==P) {
          //     result[P].push(Q);
          //   }
          //   for(const i = 0; i < result[P].length; i++) {
          //     if(result[P][i] < Q) {
          //       result[P].splice(i, 0, Q);
          //     }
          //   }
          // }
        }
      }
    }

    // for (let P = 0; P < this.nsize; P++) {
    //   result[P].sort((a, b) => a - b);
    // }

  }

  getCsr(portrait, I, J, Val, ) {

    const N = this.nsize * this.udim;

    // let N_free = 0;
    // flag.length = N;
    // for(let i = 0; i < N; i++) {
    //   flag[i] = this.bound[i] === undefined ? N_free++ : -1;
    // }

    I.length = N + 1;
    // I.length = N_free + 1;
    I.fill(0);

    // количество коэффициентов в каждой строке
    for(let P = 0; P < this.nsize; P++) {
      for(let k = 0; k < portrait[P].length; k++) {
        const Q = portrait[P][k];

        for(let i = 0; i < this.udim; i++) {
          I[P*this.udim + i + 1] += this.udim;

          if(P !== Q) {
            I[Q*this.udim + i + 1] += this.udim;
          }
        }
      }
    }

    // начала строк
    for(let i = 0; i < N; i++) {
      I[i + 1] += I[i];
    }

    J.length = I[N];
    Val.length = I[N];
    Val.fill(0);

    const next = I.slice(0, N);

    // столбцы
    for(let P = 0; P < this.nsize; P++) {
      for(let k = 0; k < portrait[P].length; k++) {
        const Q = portrait[P][k];

        for(let i = 0; i < this.udim; i++) {
          const row = P*this.udim + i;

          for(let j = 0; j < this.udim; j++) {
            const col = Q*this.udim + j;

            J[next[row]++] = col;

            if(P !== Q) {
              J[next[col]++] = row;
            }
          }
        }
      }
    }

  }

  getCsrIndex(row, col, I, J) {

    let left = I[row];
    let right = I[row + 1] - 1;

    while(left <= right) {
      const mid = Math.floor((left + right) / 2);

      if(J[mid] === col) {
        return mid;
      }

      if(J[mid] < col) {
        left = mid + 1;
      }
      else{
        right = mid - 1;
      }
    }

    throw new RangeError("Позиция отсутствует в CSR");

  }

  applyKinematicCsr(N, u, f, I, J, Val) {

    let nz = 0;
    let start = I[0];

    for(let p = 0; p < N; p++) {
      const end = I[p + 1]; // старый конец строки
      I[p] = nz;            // новое начало строки

      for(let k = start; k < end; k++) {
        const q = J[k];
        const value = Val[k];

        if(u[p] !== undefined) {
          if (q !== p)
            continue;
          f[p] = value * u[p];
        }
        else if(u[q] !== undefined) {
          f[p] -= value * u[q];
          continue;
        }

        if (value === 0)
          continue;

        J[nz] = q;
        Val[nz] = value;
        nz++;
      }

      start = end;
    }

    I[N] = nz;
    J.length = nz;
    Val.length = nz;

  }

  infiniteData(load) {
    const parent = new Array(this.nsize);
    const ray = new Array(this.nsize);
    const count = new Array(this.nsize).fill(0);
    const pressure = new Array(4 * this.esize).fill(0);
    const faces = [];
    const bases = [];

    for (const [ie, face, p] of this.surfaceLoads) {
      pressure[4 * ie + face] += p;
    }

    for (let ie = 0; ie < this.esize; ie++) {
      if (!this.infinite[ie]) continue;

      const [P, Q, Q1, P1] = this.elem.slice(4 * ie, 4 * ie + 4);
      const x = i => this.node[2*i];
      const y = i => this.node[2*i + 1];
      const ax = x(Q) - x(P), ay = y(Q) - y(P);
      const bx = x(Q1) - x(P1), by = y(Q1) - y(P1);
      const ex = x(P1) - x(P), ey = y(P1) - y(P);
      const sign = Math.sign(ax*ey - ay*ex);

      // Внешняя нормаль к грани и заданное на ней давление.
      const face = (f, dx, dy) => {
        const L = Math.hypot(dx, dy);
        return [sign*dy/L, -sign*dx/L, pressure[4*ie + f]];
      };

      // Направление RR1; для равных параллельных лучей берём направление PP1.
      let dx = bx - ax, dy = by - ay;
      if (dx === 0 && dy === 0) {
        dx = ex;
        dy = ey;
      }
      faces.push(face(1, dx, dy));

      parent[Q] = P;
      parent[Q1] = P1;
      ray[Q] = face(0, ax, ay);
      ray[Q1] = face(2, -bx, -by);
      count[Q]++;
      count[Q1]++;
      bases.push([P, P1, -sign*ey, sign*ex]);
    }

    // Общий луч двух элементов является внутренней гранью.
    for (let q = 0; q < this.nsize; q++) {
      if (count[q] === 1) faces.push(ray[q]);
    }

    let xx = 0, yy = 0, xy = 0;
    if (faces.length) {
      const [nx, ny, p] = faces[0];
      let p2 = 0;
      for (const [mx, my, pm] of faces) {
        if (Math.abs(nx*my - ny*mx) > 1e-10) {
          p2 = pm;
          break;
        }
      }
      xx = -p*nx*nx - p2*ny*ny;
      yy = -p*ny*ny - p2*nx*nx;
      xy = (p2 - p)*nx*ny;
    }

    // Вычитаем тягу дальнего поля на основании; nxL, nyL включают его длину.
    for (const [P, P1, nxL, nyL] of bases) {
      for (const i of [P, P1]) {
        load[2*i]     -= this.thikness/2 * (xx*nxL + xy*nyL);
        load[2*i + 1] -= this.thikness/2 * (xy*nxL + yy*nyL);
      }
    }
    return {parent, xx, yy, xy};
  }

  addSurfaceLoads(load) {
    const gauss = [-1 / Math.sqrt(3), 1 / Math.sqrt(3)];
    const weight = [1, 1];

    // [xi1Start, xi2Start, dxi1/ds, dxi2/ds]
    // s: [-1, 1]
    const edges = [
      [ 0, -1,  1,  0], // 0 -> 1
      [ 1,  0,  0,  1], // 1 -> 2
      [ 0,  1, -1,  0], // 2 -> 3
      [-1,  0,  0, -1], // 3 -> 0
    ];

    const shape = new Array(this.edim);
    const deriv = new Array(this.ndim * this.edim);
    const jac = new Array(4);

    for (const [ie, face, pressure] of this.surfaceLoads) {
      if (this.infinite[ie] && face !== 3) continue;
      const nodes = this.elem.slice(
        ie * this.edim,
        (ie + 1) * this.edim
      );

      const x = nodes.map(n => this.node[n * this.ndim]);
      const y = nodes.map(n => this.node[n * this.ndim + 1]);

      const [xi1Start, xi2Start, dxi1, dxi2] = edges[face];

      for (let g = 0; g < gauss.length; g++) {
        const s = gauss[g];

        const xi1 = xi1Start + s * dxi1;
        const xi2 = xi2Start + s * dxi2;

        this.getForm(shape, xi1, xi2);
        this.getFormDeriv(deriv, xi1, xi2);
        this.getJacMartix_opt(jac, deriv, x, y);

        // производные физических координат по s
        const dxDs = jac[0] * dxi1 + jac[1] * dxi2;
        const dyDs = jac[2] * dxi1 + jac[3] * dxi2;

        const Js = Math.hypot(dxDs, dyDs);
        const orientation = Math.sign(this.getJacobian(jac));

        // внешняя нормаль
        const nx = orientation * dyDs / Js;
        const ny = -orientation * dxDs / Js;

        for (let p = 0; p < this.edim; p++) {
          const k =
            shape[p] * pressure * this.thikness * Js * weight[g];

          // индекс компоненты Fx глобального узла nodes[p]
          const dof = nodes[p] * this.udim;

          load[dof] -= k * nx;
          load[dof + 1] -= k * ny;
        }
      }
    }
  }




//   applyKinematicCsr(N, u, f, I, J, Val) {
//
//     for(let p = 0; p < N; p++) {
//       if(u[p] !== undefined) {
//         for(let k = I[p]; k < I[p + 1]; k++) {
//           if(J[k] === p) {
//             f[p] = Val[k] * u[p];
//           }
//           else {
//             Val[k] = 0;
//           }
//         }
//       }
//       else{
//         for(let k = I[p]; k < I[p + 1]; k++) {
//           const q = J[k];
//           if(u[q] !== undefined) {
//             f[p] -= Val[k] * u[q];
//             Val[k] = 0;
//           }
//         }
//       }
//     }
//
//   }

  printSCR_Matrix_new(M, N, nz, Val, I, J) {

    const row = new Array(N);

    console.log('Matrix from CSR');

    for(let i = 0; i < M; i++) {
      row.fill(0);

      for(let k = I[i]; k < I[i + 1]; k++) {
        row[J[k]] = Val[k];
      }

      let line = '';

      for(let j = 0; j < N; j++) {
        const value = row[j] === 0 ? '-' : row[j].toExponential(6);
        line += value.padStart(13);
      }

      console.log(line);
    }

  }


  solve() {

    const flag_a = 'v';

    const flag_b = 'v';

    const gauss = [-1 / Math.sqrt(3), 1 / Math.sqrt(3)];
    const weight = [1, 1];

    // const gauss = [0];
    // const weight = [2];

    const gauss2 = [-1 / Math.sqrt(3), 1 / Math.sqrt(3)];
    const weight2 = [1, 1];

    const portrait = [];
    this.getPortrait(portrait);
    console.log(portrait);
    const I = [];
    const J = [];
    const Val = [];

    this.getCsr(portrait, I, J, Val);

    const v = this.elastic[1];
    const E = this.elastic[0];

    let lambda;
    if (this.flag === "ПД") {
      lambda = v*E / ((1+v) * (1-2*v));
    } else {
      lambda = v*E / (1-v*v);
    }
    const mu = E / (2 * (1 + v));

    const sigmaT = this.alpha * this.thetta * (this.flag === "ПД" ? 3 * lambda + 2 * mu : E / (1 - v));

    const centerDeriv = new Array(this.ndim * this.edim);
    this.getFormDeriv(centerDeriv, 0, 0);

    const N = this.nsize * this.udim;

    const load = this.load.slice();
    const {parent, xx, yy, xy} = this.infiniteData(load);

    const A = lambda + 2*mu, den = (A-lambda)*(A+lambda);
    const ex = (A*xx - lambda*yy)/den;
    const ey = (A*yy - lambda*xx)/den;
    const exy = xy/(2*mu);

    const uFar = [];
    for (let p = 0; p < this.nsize; p++) {
      const x = this.node[2*p] - this.node[0];
      const y = this.node[2*p + 1] - this.node[1];
      uFar.push(ex*x + exy*y, exy*x + ey*y);
    }

    this.addSurfaceLoads(load);

    const gaussDeriv = new Array(gauss.length * gauss.length);
    for(let i = 0; i < gauss.length; i++) {
      for(let j = 0; j < gauss.length; j++) {
        const g = i * gauss.length + j;
        gaussDeriv[g] = new Array(this.ndim * this.edim);
        this.getFormDeriv(gaussDeriv[g], gauss[i], gauss[j]);
      }
    }

    const P = new Array(this.edim);
    const x = new Array(this.edim);
    const y = new Array(this.edim);

    const deriv = new Array(this.ndim * this.edim);
    const dNdx = new Array(this.edim);
    const dNdy = new Array(this.edim);
    const jacMatrix = new Array(this.ndim * this.ndim);
    const jacInverse = new Array(this.ndim * this.ndim);

    const block = new Array(this.udim * this.udim);
    const elemStiffness = new Array(this.kdim * this.kdim);

    // Сборка матрицы
    for (let ie = 0; ie < this.esize; ie++) {

      for (let p = 0; p < this.edim; p++) {
        P[p] = this.elem[ie * this.edim + p];
        x[p] = this.node[P[p] * this.ndim + 0];
        y[p] = this.node[P[p] * this.ndim + 1];
      }

      for (let i = 0; i < this.kdim * this.kdim; i++) {
        elemStiffness[i] = 0;
      }

      // Интегрирование
      for (let i = 0; i < gauss.length; i++) {
        for (let j = 0; j < gauss.length; j++) {

          const finite = gaussDeriv[i * gauss.length + j];
          const [geometry, deriv] = this.infinite[ie]
            ? this.infiniteDeriv(gauss[i], gauss[j])
            : [finite, finite];

          this.getJacMartix_opt(jacMatrix, geometry, x, y);

          const det = this.getJacobian(jacMatrix);
          this.getJacInverse(jacInverse, jacMatrix);

          for (let p = 0; p < this.edim; p++) {
            dNdx[p] = jacInverse[0] * deriv[p]
                      + jacInverse[2] * deriv[this.edim + p];
            dNdy[p] = jacInverse[1] * deriv[p]
                      + jacInverse[3] * deriv[this.edim + p];
          }

          // const xi1 = gauss[i];
          // const xi2 = gauss[j];

          // this.getFormDeriv(deriv, xi1, xi2);
          // this.getJacMartix(jacMatrix, xi1, xi2,
          //   x[0], x[1], x[2], x[3],
          //   y[0], y[1], y[2], y[3]);

          // const det = this.getJacobian(jacMatrix);
          // this.getJacInverse(jacInverse, jacMatrix);

          // // Производные по x, y
          // for (let p = 0; p < this.edim; p++) {
          //   dNdx[p] = jacInverse[0] * deriv[p]
          //             + jacInverse[2] * deriv[this.edim + p];
          //   dNdy[p] = jacInverse[1] * deriv[p]
          //             + jacInverse[3] * deriv[this.edim + p];
          // }

          const k = this.thikness * Math.abs(det) * weight[i] * weight[j];

          if (!this.infinite[ie]) {
            for (let p = 0; p < this.edim; p++) {
              load[2 * P[p]]     -= k * (xx * dNdx[p] + xy * dNdy[p]);
              load[2 * P[p] + 1] -= k * (xy * dNdx[p] + yy * dNdy[p]);

              load[2 * P[p]]     += k * sigmaT * dNdx[p];
              load[2 * P[p] + 1] += k * sigmaT * dNdy[p];
            }
          }

          for (let p = 0; p < this.edim; p++) {
            for (let q = 0; q < this.edim; q++) {

              block[0] = (lambda + 2*mu) * dNdx[p] * dNdx[q]
                          + mu * dNdy[p] * dNdy[q];
              block[1] = lambda * dNdx[p] * dNdy[q]
                          + mu * dNdy[p] * dNdx[q];
              block[2] = lambda * dNdy[p] * dNdx[q]
                          + mu * dNdx[p] * dNdy[q];
              block[3] = (lambda + 2*mu) * dNdy[p] * dNdy[q]
                          + mu * dNdx[p] * dNdx[q];

              if (flag_a === 'a') {
                block[0] += mu / (6 * k);
                block[3] += mu / (6 * k);
              }

              let trace = 0;
              const shar = new Array(4).fill(0);

//               const [geometry, deriv] = this.infinite[ie]
//                 ? this.infiniteDeriv(gauss[i], gauss[j])
//                 : [finite, finite];
//
//               this.getJacMartix_opt(jacMatrix, geometry, 0, 0);
//
//               const det = this.getJacobian(jacMatrix);
//               this.getJacInverse(jacInverse, jacMatrix);

              // for (let p = 0; p < this.edim; p++) {
              //   dNdx[p] = jacInverse[0] * deriv[p]
              //             + jacInverse[2] * deriv[this.edim + p];
              //   dNdy[p] = jacInverse[1] * deriv[p]
              //             + jacInverse[3] * deriv[this.edim + p];
              // }

              var grad0, k0;
              let center = 0;

              const bulk = lambda + 2 * mu / 3;
              if (flag_b === 'b') {
                shar[0] = bulk * dNdx[p] * dNdx[q];
                shar[1] = bulk * dNdx[p] * dNdy[q];
                shar[2] = bulk * dNdy[p] * dNdx[q];
                shar[3] = bulk * dNdy[p] * dNdy[q];
              }


              for (let a = 0; a < this.udim; a++) {
                for (let b = 0; b < this.udim; b++) {
                  const row = p * this.udim + a;
                  const col = q * this.udim + b;
                  elemStiffness[row * this.kdim + col] += k * (block[a * this.udim + b] - shar[a * this.udim + b]);
                }
              }
//               this.getJacMartix_opt(jacMatrix, geometry, 0, 0);
//
//               const det = this.getJacobian(jacMatrix);

              if (flag_b === 'b' && i === 0 && j === 0) {
                var deriv0, k0;
                if (p === 0 && q === 0) {
                  const finite0 = new Array(this.ndim * this.edim);
                  this.getFormDeriv(finite0, 0, 0);
                  const [geometry0, shape0] = this.infinite[ie]
                    ? this.infiniteDeriv(0, 0)
                    : [finite0, finite0];

                  deriv0 = shape0;
                  this.getJacMartix_opt(jacMatrix, geometry0, x, y);
                  this.getJacInverse(jacInverse, jacMatrix);
                  k0 = 4 * this.thikness * Math.abs(this.getJacobian(jacMatrix));
                }

                const px = jacInverse[0] * deriv0[p] + jacInverse[2] * deriv0[this.edim + p];
                const py = jacInverse[1] * deriv0[p] + jacInverse[3] * deriv0[this.edim + p];
                const qx = jacInverse[0] * deriv0[q] + jacInverse[2] * deriv0[this.edim + q];
                const qy = jacInverse[1] * deriv0[q] + jacInverse[3] * deriv0[this.edim + q];

                const index = 2 * p * this.kdim + 2 * q;
                const scale = k0 * bulk;

                elemStiffness[index] += scale * px * qx;
                elemStiffness[index + 1] += scale * px * qy;
                elemStiffness[index + this.kdim] += scale * py * qx;
                elemStiffness[index + this.kdim + 1] += scale * py * qy;
              }

              shar.fill(0);
            }
          }
        }
      }

      // Сборка глобальной матрицы жёсткости
      for (let p = 0; p < this.edim; p++) {
        for (let q = 0; q < this.edim; q++) {
          for (let i = 0; i < this.udim; i++) {
            for (let j = 0; j < this.udim; j++) {
              const row = p * this.udim + i;
              const col = q * this.udim + j;
              const globalRow = P[p] * this.udim + i;
              const globalCol = P[q] * this.udim + j;

              // globalStiffness[globalRow * N + globalCol] +=
              //   elemStiffness[row * this.kdim + col];
              // let l = 0;
              // if (globalCol === globalCol) {
              //   l = mu / 6;
              // }
              // else {
              //   l = 0;
              // }
              const index = this.getCsrIndex(globalRow, globalCol, I, J);
              Val[index] += elemStiffness[row * this.kdim + col];
            }
          }
        }
      }
    }

    // if (flag_a === 'a') {

    // }


    console.log('Matrix before applying kinematic');
    this.printSCR_Matrix_new(N, N, Val.length, Val, I, J);

    const bound = this.bound.slice();

    for (let i = 0; i < N; i++) {
      if (bound[i] !== undefined) bound[i] -= uFar[i];
    }
    for (let q = 0; q < this.nsize; q++) {
      const p = parent[q];
      if (p === undefined) continue;

      for (let c = 0; c < 2; c++) {
        const i = 2*q + c, j = 2*p + c;
        load[j] += load[i]/2;
        load[i] = 0;
        if (bound[i] !== undefined) bound[j] = 2*bound[i];
        bound[i] = 0;
        Val[this.getCsrIndex(i, i, I, J)] = 1;
      }
    }

    this.applyKinematicCsr(N, bound, load, I, J, Val);
    console.log('Matrix after applying kinematic')
    // this.printSCR_Matrix_new(N, N, Val.length, Val, I, J);

    const result = new Array(N).fill(0);

    const { succesfull, error } =
        cg(N, I, J, Val, load, 1, result);

    if(!succesfull || !result.every(Number.isFinite)) {
      throw new Error(`cg: решение не получено, error = ${error}`);
    };

    for (let q = 0; q < this.nsize; q++) {
      const p = parent[q];
      if (p !== undefined) {
        result[2*q]     = result[2*p]/2;
        result[2*q + 1] = result[2*p + 1]/2;
      }
    }
    const correction = result.slice();
    for (let i = 0; i < N; i++) result[i] += uFar[i];
    this.result = result;
    printResult(this.ndim, this.node, result, 14, 6);

    // в центре конечного элемента
    const centerResults = [];
    this.getFormDeriv(deriv, 0, 0);
    for (let ie = 0; ie < this.esize; ie++) {
      const thermalStress = this.infinite[ie] ? 0 : sigmaT;
      for(let p = 0; p < this.edim; p++) {
        P[p] = this.elem[ie * this.edim + p];
        x[p] = this.node[P[p] * this.ndim];
        y[p] = this.node[P[p] * this.ndim + 1];
      }
      const [centerGeom, centerField] = this.infinite[ie]
        ? this.infiniteDeriv(0, 0)
        : [deriv, deriv];
      this.getJacMartix_opt(jacMatrix, centerGeom, x, y);
      const det = this.getJacobian(jacMatrix);
      this.getJacInverse(jacInverse, jacMatrix);

      let eps_11 = ex;
      let eps_22 = ey;
      let eps_12 = exy;

      for (let p = 0; p < this.edim; p++) {
        const dNx = jacInverse[0] * centerField[p]
                  + jacInverse[2] * centerField[this.edim + p];

        const dNy = jacInverse[1] * centerField[p]
                  + jacInverse[3] * centerField[this.edim + p];

        const ux = correction[P[p] * this.udim];
        const uy = correction[P[p] * this.udim + 1];

        eps_11 += dNx * ux;
        eps_22 += dNy * uy;
        eps_12 += 0.5 * (dNy * ux + dNx * uy);
      }

      centerResults.push({
        ie,
        x: this.infinite[ie] ? (x[1]+x[2])/2 : x.reduce((sum, value) => sum + value, 0) / this.edim,
        y: this.infinite[ie] ? (y[1]+y[2])/2 : y.reduce((sum, value) => sum + value, 0) / this.edim,

        eps_11,
        eps_22,
        eps_12,

        sigma_11: (lambda + 2 * mu) * eps_11 + lambda * eps_22 - thermalStress,
        sigma_22: lambda * eps_11 + (lambda + 2 * mu) * eps_22 - thermalStress,
        sigma_12: 2 * mu * eps_12,
        sigma_33: this.flag === "ПД"
          ? lambda * (eps_11 + eps_22) - thermalStress
          : 0,
      });
    }
//
    const e = value => value.toExponential(3).padStart(14);
    console.log(
      "  ie             x             y        eps_11        eps_22        eps_12      sigma_11      sigma_22      sigma_12"
    );
    for(const r of centerResults) {
      console.log(
        String(r.ie).padStart(4) +
        e(r.x) + e(r.y) +
        e(r.eps_11) + e(r.eps_22) + e(r.eps_12) +
        e(r.sigma_11) + e(r.sigma_22) + e(r.sigma_12)
      );
    }



// if (this.kirschSectors) {
//   const nTheta = this.kirschSectors, T = this.kirschT;
//
//   const stressAtCorner = (ie, eta) => {
//     for (let p = 0; p < 4; p++) {
//       P[p] = this.elem[4*ie + p];
//       x[p] = this.node[2*P[p]];
//       y[p] = this.node[2*P[p] + 1];
//     }
//     this.getFormDeriv(deriv, -1, eta);
//     this.getJacMartix_opt(jacMatrix, deriv, x, y);
//     this.getJacInverse(jacInverse, jacMatrix);
//
//     let epsX = 0, epsY = 0, gammaXY = 0;
//     for (let p = 0; p < 4; p++) {
//       const dNx = jacInverse[0] * deriv[p] + jacInverse[2] * deriv[4+p];
//       const dNy = jacInverse[1] * deriv[p] + jacInverse[3] * deriv[4+p];
//       const ux = result[2*P[p]], uy = result[2*P[p] + 1];
//       epsX += dNx * ux;
//       epsY += dNy * uy;
//       gammaXY += dNy * ux + dNx * uy;
//     }
//     return [
//       (lambda + 2*mu) * epsX + lambda * epsY,
//       lambda * epsX + (lambda + 2*mu) * epsY,
//       mu * gammaXY
//     ];
//   };
//
//   const rows = [];
//   let Kt = -Infinity;
//   for (let k = 0; k < nTheta; k++) {
//     const prev = stressAtCorner((k + nTheta - 1) % nTheta, 1);
//     const next = stressAtCorner(k, -1);
//     const sx = (prev[0] + next[0]) / 2;
//     const sy = (prev[1] + next[1]) / 2;
//     const txy = (prev[2] + next[2]) / 2;
//
//     const theta = 2 * Math.PI * k / nTheta;
//     const c = Math.cos(theta), s = Math.sin(theta);
//     const hoop = (sx*s*s + sy*c*c - 2*txy*s*c) / T;
//     Kt = Math.max(Kt, hoop);
//
//     if (k === 0 || k === nTheta/8 || k === nTheta/4) {
//       rows.push({
//         "θ, град": 360 * k / nTheta,
//         "σθθ, МКЭ": hoop.toFixed(6),
//         "σθθ, Кирш": (1 - 2*Math.cos(2*theta)).toFixed(6),
//         "σrr, МКЭ": ((sx*c*c + sy*s*s + 2*txy*s*c) / T).toFixed(6),
//         "τrθ, МКЭ": (((sy-sx)*c*s + txy*(c*c-s*s)) / T).toFixed(6)
//       });
//     }
//   }
//   console.table(rows);
//   return 0;
// }
    return 0;
  }

}

export { Isoparametric2d }
