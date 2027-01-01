#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent28()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-3.144088,227.8704,17.8165);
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
   
   Double_t g_avg_et_cent28_fx1069[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent28_fy1069[8] = { 0.07927794, 0.312676, 0.9297714, 2.307706, 4.283004, 6.859194, 10.06626, 12.89882 };
   Double_t g_avg_et_cent28_fex1069[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent28_fey1069[8] = { 0.000139587, 0.0005555697, 0.001672193, 0.004205129, 0.007908133, 0.01283609, 0.01891865, 0.02443053 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent28_fx1069,g_avg_et_cent28_fy1069,g_avg_et_cent28_fex1069,g_avg_et_cent28_fey1069);
   gre->SetName("g_avg_et_cent28");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent281069 = new TH1F("Graph_g_avg_et_cent281069","Graph",100,0,185.8);
   Graph_g_avg_et_cent281069->SetMinimum(0);
   Graph_g_avg_et_cent281069->SetMaximum(16.76847);
   Graph_g_avg_et_cent281069->SetDirectory(nullptr);
   Graph_g_avg_et_cent281069->SetStats(0);
   Graph_g_avg_et_cent281069->SetLineWidth(2);
   Graph_g_avg_et_cent281069->SetMarkerStyle(20);
   Graph_g_avg_et_cent281069->SetMarkerSize(1.2);
   Graph_g_avg_et_cent281069->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent281069->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent281069->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent281069->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent281069->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent281069->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent281069->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent281069->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent281069->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent281069->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent281069->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent281069->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent281069->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent281069->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent281069->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent281069->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent281069->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent281069->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent281069->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent281069->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent281069);
   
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
      tex = new TLatex(0.19,0.75,"56-58%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
