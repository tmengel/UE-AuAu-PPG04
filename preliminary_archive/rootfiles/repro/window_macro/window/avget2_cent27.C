#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent27()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:34 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-20133.81,225.6143,114098.3);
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
   
   Double_t g_avg_et2_cent27_fx1148[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent27_fy1148[8] = { 79.09674, 481.4848, 4864.787, 20415.27, 52041.29, 97624.23, 148518.7, 86468.76 };
   Double_t g_avg_et2_cent27_fex1148[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent27_fey1148[8] = { 0.139818, 1.074831, 13.17566, 62.25106, 168.2104, 326.9337, 507.5379, 299.8676 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent27_fx1148,g_avg_et2_cent27_fy1148,g_avg_et2_cent27_fex1148,g_avg_et2_cent27_fey1148);
   gre->SetName("g_avg_et2_cent27");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent271148 = new TH1F("Graph_g_avg_et2_cent271148","Graph",100,0,185.8);
   Graph_g_avg_et2_cent271148->SetMinimum(1);
   Graph_g_avg_et2_cent271148->SetMaximum(107386.6);
   Graph_g_avg_et2_cent271148->SetDirectory(nullptr);
   Graph_g_avg_et2_cent271148->SetStats(0);
   Graph_g_avg_et2_cent271148->SetLineWidth(2);
   Graph_g_avg_et2_cent271148->SetMarkerStyle(20);
   Graph_g_avg_et2_cent271148->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent271148->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent271148->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent271148->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent271148->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent271148->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent271148->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent271148->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent271148->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent271148->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent271148->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent271148->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent271148->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent271148->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent271148->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent271148->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent271148->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent271148->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent271148->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent271148->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent271148);
   
   gre->Draw("apl");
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
      tex = new TLatex(0.19,0.75,"54-56%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
