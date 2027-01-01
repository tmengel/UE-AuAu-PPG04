#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent22()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-6.152875,227.8704,34.86629);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent22_fx1063[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent22_fy1063[8] = { 0.1546032, 0.6102694, 1.816868, 4.513304, 8.381895, 13.42797, 19.69879, 25.24257 };
   Double_t g_avg_et_cent22_fex1063[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent22_fey1063[8] = { 0.0002042623, 0.0008128665, 0.002443741, 0.006133782, 0.01155144, 0.01869709, 0.02761737, 0.03564579 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent22_fx1063,g_avg_et_cent22_fy1063,g_avg_et_cent22_fex1063,g_avg_et_cent22_fey1063);
   gre->SetName("g_avg_et_cent22");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent221063 = new TH1F("Graph_g_avg_et_cent221063","Graph",100,0,185.8);
   Graph_g_avg_et_cent221063->SetMinimum(0);
   Graph_g_avg_et_cent221063->SetMaximum(32.81533);
   Graph_g_avg_et_cent221063->SetDirectory(nullptr);
   Graph_g_avg_et_cent221063->SetStats(0);
   Graph_g_avg_et_cent221063->SetLineWidth(2);
   Graph_g_avg_et_cent221063->SetMarkerStyle(20);
   Graph_g_avg_et_cent221063->SetMarkerSize(1.2);
   Graph_g_avg_et_cent221063->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent221063->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent221063->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent221063->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent221063->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent221063->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent221063->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent221063->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent221063->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent221063->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent221063->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent221063->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent221063->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent221063->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent221063->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent221063->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent221063->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent221063->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent221063->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent221063->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent221063);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"44-46%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
