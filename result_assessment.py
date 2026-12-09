"""Shared result labels for the desktop and exported reports."""
VISUAL_LABELS = {
    'not_requested': '未启用',
    'unavailable': '未完成（配置缺失或接口异常）',
    'passed': 'VLM 审图通过',
    'review_required': 'VLM 建议复核',
    'not_reviewed_incomplete_anchor': '基础精修未通过，未审图',
}
MODE_LABELS = {'quantitative': '日常定量', 'advanced': '高级结构精修', 'legacy': '旧流程'}


def assessment(state):
    quality = state.get('quality', {})
    status = state.get('status')
    finished = state.get('calculation_finished') or status in {'complete', 'needs_review', 'failed', 'cancelled'}
    if status == 'failed':
        numerical = '运行失败'
    elif status == 'cancelled':
        numerical = '已停止'
    elif quality.get('numerical_converged'):
        numerical = '基础精修收敛'
    elif finished:
        numerical = '基础精修未全部收敛'
    else:
        numerical = '待完成'
    physical = ('通过' if quality.get('physical_checks_passed') else '需复核') if quality.get('physical_checks_passed') or quality.get('physical_errors') else '未完成'
    visual = quality.get('visual_review_status', quality.get('visual_verdict'))
    if visual == 'not_suspicious':
        visual = 'passed' if quality.get('automatic_visual_acceptance') or quality.get('operator_accepted') else 'review_required'
    elif visual == 'suspicious':
        visual = 'review_required'
    visual_label = VISUAL_LABELS.get(visual, '未审查')
    rollbacks = state.get('rollbacks', [])
    review_items = [*quality.get('physical_errors', []), *quality.get('diagnostic_flags', [])]
    if state.get('refinement_mode')=='advanced' and finished:
        for group, label in [('coordinates', '原子坐标'), ('thermal', '共享 Uiso')]:
            gate = next((entry for entry in reversed(state.get('structure_gates', [])) if entry['group']==group), None)
            if gate and not gate.get('opened'):
                errors = gate.get('physical_and_prerequisite_errors', [])
                reason = '、'.join(errors) or gate.get('visual_reason', '未通过结构放行检查')
                review_items.append(label+'保持初值：'+reason)
    if rollbacks:
        latest = rollbacks[-1]
        rollback_label = f"已回退 {len(rollbacks)} 次 · {latest['label']}：" + latest['reason']
    elif state.get('failed_groups'):
        rollback_label = '未通过的参数组：' + '、'.join(state['failed_groups'])
    else:
        rollback_label = ''
    mass_label = '单一输入晶相的归一化比例' if state.get('phase_count')==1 else '输入晶相归一化质量分数'
    if (status in {'failed', 'cancelled'} or finished and not quality.get('numerical_converged')):
        mass_label += '（部分结果）'
    elif review_items or quality.get('exploratory_structure_stages') or quality.get('parameter_strategy_degraded') or quality.get('failed_groups') or visual != 'passed':
        mass_label += '（待复核）'
    return {'numerical': numerical, 'physical': physical, 'visual': visual_label,
            'rollback': rollback_label, 'review_items': review_items, 'mass_label': mass_label}

