#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.ticker import MultipleLocator
from matplotlib.patches import Polygon
from scipy import stats


def prepare_data(data_file='data/jet_data_basic.csv'):
    """
    从CSV文件加载和准备喷流数据分析数据
    
    参数:
    data_file: CSV数据文件路径
    
    返回:
    all_jets_list, categories
    """
    print(f"正在加载数据 {data_file}...")
    
    # 检查文件是否存在
    if not os.path.exists(data_file):
        raise FileNotFoundError(f"未找到数据文件: {data_file}")
    
    # 从CSV读取数据
    df = pd.read_csv(data_file)
    
    # 将DataFrame转换回列表格式
    all_jets_list = []
    
    # 创建列表结构并初始化参数
    for _, row in df.iterrows():
        # 提取基本参数
        name = row['name']
        proper_motion = row['proper_motion']
        distance = row['distance']
        inclination = row['inclination']
        accretor_type = row['accretor_type']
        precession_class = row['precession_class']
        spin_reflection = row['spin_reflection']
        spin_continuum = row['spin_continuum']
        spin_qpo = row['spin_qpo']
        
        # 初始化派生量
        apparent_speed = 0
        beta = 0
        gamma = 0
        beta_gamma = 0
        
        # 快速/慢速分类将在计算beta*gamma后确定
        fast_slow = ""
        
        # 按原始格式创建喷流条目
        jet = [
            name, proper_motion, distance, apparent_speed,
            inclination, beta, gamma, beta_gamma,
            accretor_type, fast_slow, precession_class,
            spin_reflection, spin_continuum, spin_qpo
        ]
        
        all_jets_list.append(jet)
    
    # 计算派生量
    
    # 将视向运动和距离转换为以c为单位的视向速度
    for jet in all_jets_list:
        jet[3] = (jet[1]/173.0) * jet[2]

    # 计算内在beta
    for jet in all_jets_list:
        theta_rad = np.radians(jet[4])
        if jet[3] > 0:
            beta = jet[3] / (np.sin(theta_rad) + jet[3] * np.cos(theta_rad))
            jet[5] = clip(beta, 0, 0.90)
        else:
            jet[5] = 0

    # 计算内在gamma
    for jet in all_jets_list:
        if jet[5] > 0:
            jet[6] = 1 / np.sqrt(1 - jet[5]**2)
        else:
            jet[6] = 1

    # 计算 beta*gamma
    for jet in all_jets_list:
        jet[7] = jet[5] * jet[6]
    
    # 确定快速/慢速分类
    for jet in all_jets_list:
        if jet[7] > 2.0:
            jet[9] = ">F"
        elif jet[7] > 1.0:
            jet[9] = "F"
        else:
            jet[9] = "S"

    # 手动设置4U1543的下限值
    for jet in all_jets_list:
        if jet[0] == "4U1543":
            jet[5] = 0.982
            jet[6] = 5.3
            jet[7] = 5.2
            jet[9] = ">F"
            
    # 按名称识别特定喷流进行分类
    jet_dict = {jet[0]: jet for jet in all_jets_list}
    
    # 创建分类
    categories = {}
    
    # 所有喷流
    alljets = all_jets_list
    categories['alljets'] = alljets
    
    # 所有黑洞
    bh = [jet for jet in all_jets_list if jet[8] == "BH" or jet[8] == "BH?"]
    categories['bh'] = bh
    
    # 未知类型
    unknourf = [jet for jet in all_jets_list if jet[8] == "?"]
    categories['unknourf'] = unknourf
    
    # 所有中子星
    nsnourf = [jet for jet in all_jets_list if jet[8] == "NS"]
    categories['nsnourf'] = nsnourf
    
    # 进动喷流
    prec = [jet for jet in all_jets_list if jet[10] == "P"]
    categories['prec'] = prec
    
    # 单次喷流
    singlenourf = [jet for jet in all_jets_list if jet[10] == "?"]
    categories['singlenourf'] = singlenourf
    
    # 多次同方向喷流
    fixednourf = [jet for jet in all_jets_list if jet[10] == "L" or jet[10] == "L?"]
    categories['fixednourf'] = fixednourf
    
    # 无进动证据
    nonprecnourf = [jet for jet in all_jets_list if jet[10] != "P"]
    categories['nonprecnourf'] = nonprecnourf
    
    # 反射自旋
    reflection_jets = [jet for jet in bh if jet[11] > 0]  # 有反射自旋测量的所有喷流
    reflections = [jet for jet in reflection_jets if jet[9] != ">F"]  # 直接测量
    reflectionslimits = [jet for jet in reflection_jets if jet[9] == ">F"]  # βγ下限
    categories['reflections'] = reflections
    categories['reflectionslimits'] = reflectionslimits

    # 连续谱自旋
    continuum_jets = [jet for jet in bh if jet[12] > 0]  # 有连续谱自旋测量的所有喷流
    continuums = [jet for jet in continuum_jets if jet[9] != ">F"]  # 直接测量
    continuumslimits = [jet for jet in continuum_jets if jet[9] == ">F"]  # βγ下限
    categories['continuums'] = continuums
    categories['continuumslimits'] = continuumslimits

    # QPO自旋
    qpo_jets = [jet for jet in bh if jet[13] > 0]  # 有QPO自旋测量的所有喷流
    qpos = [jet for jet in qpo_jets if jet[9] != ">F"]  # 直接测量
    qposlimits = [jet for jet in qpo_jets if jet[9] == ">F"]  # βγ下限
    categories['qpos'] = qpos
    categories['qposlimits'] = qposlimits
    
    # 创建配对数据 (自旋值, βγ值)
    rr = [(jet[11], jet[7]) for jet in reflections]
    rrl = [(jet[11], jet[7]) for jet in reflectionslimits]
    categories['rr'] = rr
    categories['rrl'] = rrl
    
    cc = [(jet[12], jet[7]) for jet in continuums]
    ccl = [(jet[12], jet[7]) for jet in continuumslimits]
    categories['cc'] = cc
    categories['ccl'] = ccl
    
    qq = [(jet[13], jet[7]) for jet in qpos]
    qql = [(jet[13], jet[7]) for jet in qposlimits]
    categories['qq'] = qq
    categories['qql'] = qql

    
    # 定义绘图三角形坐标
    triangle_points = {
        't1_points': np.array([[3.25, 5], [3.25, 0], [4, 2.5]]),
        't1a_points': np.array([[5.775, 1], [5.75, 0], [6.25, 0.5]]),
        't2_points': np.array([[3.25, 5], [3.25, 0], [4.05, 2.5]]),
        't2a_points': np.array([[5.5, 1], [5.5, 0], [6.3, 0.5]]),
        't3_points': np.array([[3.25, 4], [3.25, 0], [3.5, 2]]),
        't3a_points': np.array([[5.75, 1], [5.75, 0], [6, 0.5]]),
        't4_points': np.array([[2.3, 6], [2.3, 0], [2.59, 3]]),
        't4a_points': np.array([[5.3, 1], [5.3, 0], [5.5, 0.5]])
    }
    categories['triangle_points'] = triangle_points
    
    return all_jets_list, categories


def clip(value, min_val, max_val):
    """将值限制在最小和最大范围内"""
    return max(min_val, min(max_val, value))


def create_physics_plots(data, triangle_points, light_gray, gray, blue, green, red):
    """创建带三角形注释的物理学图"""
    
    # 设置自定义样式
    plt.rcParams.update({
        'font.size': 14,
        'font.family': 'serif',
        'axes.labelsize': 18,
        'axes.titlesize': 20,
        'xtick.labelsize': 14,
        'ytick.labelsize': 14,
        'legend.fontsize': 16,
        'figure.figsize': (10, 7),
        'axes.linewidth': 1.0,
        'axes.edgecolor': 'black',
    })
    
    # 图6: 按源类型分类的Beta*Gamma直方图
    betagamma_bins = np.arange(0.0, 6.0 + 0.25, 0.25)
    fig6, ax6 = create_histogram(
        [data['bh_betagammas'], data['ns_betagammas'], data['unknown_betagammas']], 
        betagamma_bins, 
        [gray, blue, green], 
        "", 
        "βΓ", 
        [0.0, 6.0], 
        [0, 6.5],
        ["BH", "NS", "unknown CO"]
    )
    add_triangles(ax6, [triangle_points['t4_points'], triangle_points['t4a_points']])
    plt.tight_layout()
    plt.savefig('physics3c.png', dpi=300)
    plt.savefig('output/FIG3.png', dpi=300)

    # 图9: 三类分类直方图
    fig9, ax9 = create_histogram(
        [data['prec_betagammas'], data['fixed_betagammas'], data['single_betagammas']], 
        betagamma_bins, 
        [red, blue, 'white'], 
        "", 
        "βΓ", 
        [0.0, 6.0], 
        [0, 6.5],
        ["precessing", "fixed axis", "single"]
    )
    add_triangles(ax9, [triangle_points['t4_points'], triangle_points['t4a_points']])
    plt.tight_layout()
    plt.savefig('prec3way.png', dpi=300)
    plt.savefig('output/FIG1.png', dpi=300)


def create_spin_speed_plots(rr, rrl, cc, ccl, qq, qql):
    """创建自旋vs速度关联图"""
    
    # 设置自定义样式
    plt.rcParams.update({
        'font.size': 14,
        'font.family': 'serif',
        'axes.labelsize': 18,
        'axes.titlesize': 20,
        'xtick.labelsize': 14,
        'ytick.labelsize': 14,
        'legend.fontsize': 16,
        'figure.figsize': (10, 7),
        'axes.linewidth': 1.0,
        'axes.edgecolor': 'black',
    })
    
    # 创建组合图
    fig_combined = plt.figure(figsize=(8, 18))
    gs = gridspec.GridSpec(3, 1, figure=fig_combined)

    # 反射图
    ax1 = fig_combined.add_subplot(gs[0, 0])
    ax1.scatter([x for x, y in rr], [y for x, y in rr], color='blue', s=100, marker='o', label='Measurement')
    ax1.scatter([x for x, y in rrl], [y for x, y in rrl], color='blue', s=150, marker='^', label='βγ lower limit')
    ax1.set_xlabel("BH Spin (Reflection)", fontsize=16)
    ax1.set_ylabel("βΓ", fontsize=16)
    ax1.set_xlim(0, 1)
    ax1.grid(True, linestyle='dotted', alpha=0.6)
    ax1.legend()

    # 连续谱图
    ax2 = fig_combined.add_subplot(gs[1, 0])
    ax2.scatter([x for x, y in cc], [y for x, y in cc], color='blue', s=100, marker='o', label='Measurement')
    ax2.scatter([x for x, y in ccl], [y for x, y in ccl], color='blue', s=150, marker='^', label='βγ lower limit')
    ax2.set_xlabel("BH Spin (Continuum)", fontsize=16)
    ax2.set_ylabel("βΓ", fontsize=16)
    ax2.set_xlim(0, 1)
    ax2.grid(True, linestyle='dotted', alpha=0.6)
    ax2.legend()

    # QPO图
    ax3 = fig_combined.add_subplot(gs[2, 0])
    ax3.scatter([x for x, y in qq], [y for x, y in qq], color='blue', s=100, marker='o', label='Measurement')
    ax3.scatter([x for x, y in qql], [y for x, y in qql], color='blue', s=150, marker='^', label='βγ lower limit')
    ax3.set_xlabel("BH Spin (QPO)", fontsize=16)
    ax3.set_ylabel("βΓ", fontsize=16)
    ax3.set_xlim(0, 1)
    ax3.grid(True, linestyle='dotted', alpha=0.6)
    ax3.legend()

    plt.tight_layout()
    plt.savefig('spintests.png', dpi=300)
    plt.savefig('output/FIG2.png', dpi=300)


def add_triangles(ax, triangles):
    """向图中添加多个三角形"""
    for points in triangles:
        # 创建三角形补丁
        triangle = Polygon(
            points,  # 顶点数组
            closed=True,  
            facecolor='gray',
            alpha=0.2,
            edgecolor='none'
        )
        ax.add_patch(triangle)


def create_histogram(data, bins, color, title, xlabel, range_x, range_y, legend=None, edgecolor='black'):
    """创建直方图"""
    fig, ax = plt.subplots()
    
    if isinstance(data[0], list):  # 堆叠直方图
        n, bins, patches = ax.hist(
            data, 
            bins=bins, 
            stacked=True, 
            color=color, 
            edgecolor=edgecolor,
            linewidth=1.0
        )
    else:  # 单一直方图
        n, bins, patches = ax.hist(
            data, 
            bins=bins, 
            color=color, 
            edgecolor=edgecolor,
            linewidth=1.0
        )
    
    ax.set_xlabel(xlabel, fontsize=21)
    ax.set_ylabel('Frequency', fontsize=21)
    ax.set_title(title, pad=10)
    ax.set_xlim(range_x)
    ax.set_ylim(range_y)
    
    if legend:
        ax.legend(legend, loc='upper right', frameon=False)
    
    ax.grid(True, linestyle='dotted', color='#CCCCCC', alpha=0.6)
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MultipleLocator(1))
    
    for spine in ax.spines.values():
        spine.set_linewidth(1.0)
        spine.set_color('black')
    
    return fig, ax


def main():
    # 加载数据
    print("开始准备数据...")
    all_jets_list, categories = prepare_data()
    
    # 定义颜色
    light_gray = '#CCCCCC'
    gray = '#999999'
    blue = '#6495ED'      # 更亮的蓝色
    green = '#90EE90'     # 浅绿色
    red = '#FF6347'       # 红色
    
    print("生成自旋vs速度图 (FIG2)...")
    create_spin_speed_plots(
        categories['rr'], categories['rrl'],
        categories['cc'], categories['ccl'],
        categories['qq'], categories['qql']
    )
    
    # 构造数据用于物理量分布图
    extracted_data = {
        'bh_betagammas': [jet[7] for jet in categories['bh']],
        'ns_betagammas': [jet[7] for jet in categories['nsnourf']],
        'unknown_betagammas': [jet[7] for jet in categories['unknourf']],
        'prec_betagammas': [jet[7] for jet in categories['prec']],
        'nonprec_betagammas': [jet[7] for jet in categories['nonprecnourf']],
        'fixed_betagammas': [jet[7] for jet in categories['fixednourf']],
        'single_betagammas': [jet[7] for jet in categories['singlenourf']]
    }
    
    print("生成带三角形注释的物理学图 (FIG1 和 FIG3)...")
    create_physics_plots(
        extracted_data, 
        categories['triangle_points'],
        light_gray, gray, blue, green, red
    )
    
    print("所有图表已在当前目录生成成功.")


if __name__ == "__main__":
    main()