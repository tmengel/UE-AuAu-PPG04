#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-17.72399,227.8704,100.4359);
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
   
   Double_t g_avg_et_cent10_fx1051[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent10_fy1051[8] = { 0.4430608, 1.75153, 5.220555, 12.98149, 24.13604, 38.69345, 56.74633, 72.71378 };
   Double_t g_avg_et_cent10_fex1051[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent10_fey1051[8] = { 0.0003653417, 0.001453756, 0.004367383, 0.01095692, 0.02059506, 0.03338552, 0.0493703, 0.06385864 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent10_fx1051,g_avg_et_cent10_fy1051,g_avg_et_cent10_fex1051,g_avg_et_cent10_fey1051);
   gre->SetName("g_avg_et_cent10");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent101051 = new TH1F("Graph_g_avg_et_cent101051","Graph",100,0,185.8);
   Graph_g_avg_et_cent101051->SetMinimum(0);
   Graph_g_avg_et_cent101051->SetMaximum(94.52792);
   Graph_g_avg_et_cent101051->SetDirectory(nullptr);
   Graph_g_avg_et_cent101051->SetStats(0);
   Graph_g_avg_et_cent101051->SetLineWidth(2);
   Graph_g_avg_et_cent101051->SetMarkerStyle(20);
   Graph_g_avg_et_cent101051->SetMarkerSize(1.2);
   Graph_g_avg_et_cent101051->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent101051->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent101051->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent101051->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent101051->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent101051->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent101051->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent101051->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent101051->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent101051->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent101051->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent101051->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent101051->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent101051->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent101051->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent101051->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent101051->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent101051->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent101051->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent101051->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent101051);
   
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
      tex = new TLatex(0.19,0.75,"20-22%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
